// Atlas 2 sparse screen. Reuse checked adjacency buffers and V1 layouts.
#include "reduce.cpp"
#include <gsl/gsl_cdf.h>
#include <gsl/gsl_errno.h>

struct Estimate {
    U jid,site,cid,na,nb,positive;
    double ua,ub,low,high,p,se;
    U df;
};
struct GroupValue { U stamp,n; double mean,var; };

// Floor marginal SD at five percentage points, allowing for sampling noise
// and preventing constant small groups from yielding a zero standard error.
static double variance(double s, double ss, U n) {
    return n>1 ? std::max(.0025,(ss-s*s/n)/(n-1)) : 0.;
}
extern "C" double tail_t(double difference,double se,U df) {
    return std::min(1.,2*gsl_cdf_tdist_Q(std::abs(difference)/se,df));
}

extern "C" void screen(U threads,U nr,const L* off,const Edge* edges,
    const Support *sup,const U *known,U ng,const Group* groups,U nu,const Unit* units,
    const U* members,U nc,const Contrast* contrasts,const Pair* pairs,
    U ns,const U *starts,const U *ids,U role,const char* path){
    gsl_set_error_handler_off();
    vector<vector<U>> links(nr),tests(ng);
    U maxN=1;
    for(U g=0;g<ng;g++){
        maxN=std::max(maxN,groups[g].end-groups[g].start);
        for(U u=groups[g].start;u<groups[g].end;u++)
            for(U k=units[u].start;k<units[u].end;k++) links[members[k]].push_back(g);
    }
    for(U ci=0;ci<nc;ci++){
        tests[contrasts[ci].a].push_back(ci);
        tests[contrasts[ci].b].push_back(ci);
    }
    vector<double> critical(2*maxN+1);
    for(U d=1;d<critical.size();d++) critical[d]=gsl_cdf_tdist_Qinv(.025,d);
#pragma omp parallel num_threads(threads)
    {
        vector<L> depth(nr),counts(nr);
        vector<U> touched,active,activeTests,gs(ng),cs(nc);
        vector<double> ratios(nu);
        vector<float> values;
        vector<GroupValue> summaries(ng);
        Sink sites(path,"sites"),profiles(path,"profiles"),effects(path,"effects");
        U stamp=0;
#pragma omp for schedule(dynamic,32)
        for(U i=0;i<ns;i++){
            U begin=starts[i],end=starts[i+1],supported=0;
            bool psi=role==2;
            for(U z=begin;z<end;z++) supported+=sup[ids[z]].n4>=2;
            touched.clear();
            for(U z=begin;z<end;z++){
                U j=ids[z];
                for(L k=off[j];k<off[j+1];k++){
                    auto [r,x]=edges[k];
                    if(!depth[r]) touched.push_back(r);
                    depth[r]+=L(x)*(psi && z==begin ? 2 : 1);
                    if(psi && z!=begin) counts[r]+=x;
                }
            }
            U covered=0; L total=0;
            U cutoff=psi?20:10;
            for(U r:touched) if(depth[r]>=cutoff){covered++; total+=depth[r];}
            for(U z=begin;z<(psi?begin+1:end);z++){
                U j=ids[z],high=0,det=0; L num=0;
                if(psi){
                    for(U r:touched) if(depth[r]>=cutoff){
                        num+=counts[r]; det+=counts[r]>=8;
                    }
                } else {
                    for(L k=off[j];k<off[j+1];k++){
                        auto [r,x]=edges[k];
                        if(depth[r]>=cutoff){
                            num+=x; det+=x>=4;
                            high+=x>=4 && L(x)*10>=depth[r];
                        }
                    }
                }
                // Every stranded edge has site statistics. Extend to contrasts
                // if an alternative has support and the target is plausible.
                bool profile=psi || ((supported > (sup[j].n4>=2 ? 1U : 0U)) &&
                    (known[j] || high>=2 || (num*100>=total && num>=4) ||
                     (sup[j].n4>=2 && num>=8 && num*1000>=total) ||
                     (sup[j].n2>=2 && num>=4 && high>=1)));
                sites.write(SiteStats{j,role,end-begin,supported,covered,det,high,profile,total,num});
                if(!profile) continue;
                stamp++;
                active.clear(); activeTests.clear();
                auto add=[&](U r){
                    for(U g:links[r]) if(gs[g]!=stamp){gs[g]=stamp;active.push_back(g);}
                };
                if(psi){
                    for(U r:touched) add(r);
                } else {
                    for(L k=off[j];k<off[j+1];k++){
                        auto [r,x]=edges[k]; counts[r]=x; add(r);
                    }
                }
                // Evaluate each comparison touched by either side. A covered
                // zero arm is explicitly aggregated, never dropped.
                for(U g:active) for(U ci:tests[g]) if(cs[ci]!=stamp){
                    cs[ci]=stamp; activeTests.push_back(ci);
                }
                auto evaluate=[&](U g){
                    auto &v=summaries[g];
                    if(v.stamp==stamp) return;
                    auto [gid,a,b,core]=groups[g];
                    Profile p{j,role,gid,b-a};
                    values.clear();
                    double sum=0,ss=0;
                    for(U u=a;u<b;u++){
                        L d=0,x=0;
                        for(U k=units[u].start;k<units[u].end;k++){
                            U r=members[k]; d+=depth[r]; x+=counts[r];
                        }
                        p.detected+=x>=(psi?8:4);
                        if(d<cutoff){ratios[u]=-1; continue;}
                        double y=double(x)/d;
                        ratios[u]=y;sum+=y;ss+=y*y;
                        values.push_back(y);
                        p.conditional+=x>=(psi?8:4); p.high+=2*x>=d;
                        p.depth+=d; p.reads+=x;
                    }
                    p.covered=values.size();
                    v={stamp,p.covered,p.covered?sum/p.covered:0,variance(sum,ss,p.covered)};
                    if(p.covered && (core || (p.covered>=2 && p.reads>=2 && v.mean>=.005))){
                        p.mean=v.mean;
                        std::sort(values.begin(),values.end());
                        p.median=quantile(values,.5);p.q1=quantile(values,.25);p.q3=quantile(values,.75);
                        profiles.write(p);
                    }
                };
                for(U g:active) evaluate(g);
                for(U ci:activeTests){
                    auto [cid,a,b,method,first,last]=contrasts[ci];
                    evaluate(a);evaluate(b);
                    auto &ga=summaries[a],&gb=summaries[b];
                    U na=ga.n,nb=gb.n,positive=0;
                    if(!na || !nb) continue;
                    double ua=ga.mean,ub=gb.mean,se=-1;
                    U df=0;
                    if(method==1){
                        na=0;ua=ub=0;
                        double ss=0;
                        for(U k=first;k<last;k++){
                            double x=ratios[pairs[k].a],y=ratios[pairs[k].b];
                            if(x<0 || y<0) continue;
                            ua+=x;ub+=y;positive+=x>y;na++;ss+=(x-y)*(x-y);
                        }
                        if(!na) continue;
                        if(na>=3){df=na-1;se=std::sqrt(variance(ua-ub,ss,na)/na);}
                        nb=na;ua/=na;ub/=na;
                    } else if(method==2 && na>=3 && nb>=3){
                        double x=ga.var/na,y=gb.var/nb;
                        df=U((x+y)*(x+y)/(x*x/(na-1)+y*y/(nb-1)));
                        se=std::sqrt(x+y);
                    }
                    double delta=ua-ub;
                    if(!df && std::abs(delta)+1e-12<.05) continue;
                    double w=critical[df]*se;
                    effects.write(Estimate{j,role,cid,na,nb,positive,ua,ub,
                        df?std::max(-1.,delta-w):NAN,df?std::min(1.,delta+w):NAN,
                        df?tail_t(delta,se,df):-1,se,df});
                }
                if(!psi) for(L k=off[j];k<off[j+1];k++) counts[edges[k].rid]=0;
            }
            for(U r:touched){depth[r]=0;counts[r]=0;}
        }
    }
}
