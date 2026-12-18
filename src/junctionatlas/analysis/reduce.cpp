// Chromosome-local reductions. No run x junction or group x genome allocation.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <string>
#include <omp.h>
using U=uint32_t;
using L=uint64_t;
using std::vector;
struct Edge {U rid,reads;};
struct Record {U study,sample,donor;};
struct Support {L reads; U n2,n4,n10,n20,samples,donors,studies,replicated;};

extern "C" int support(U threads,U n,U nr,const L* off,const Edge* edges,
                         const Record* records,Support* output){
    int invalid=0;
#pragma omp parallel num_threads(threads) reduction(|:invalid)
    {
        vector<U> seen(nr+1),studies(nr+1),samples(nr+1),donors(nr+1),first(nr+1);
#pragma omp for schedule(dynamic,1024)
        for(U j=0;j<n;j++){
            Support s{};
            for(L k=off[j];k<off[j+1];k++){
                auto e=edges[k];
                if(e.rid>=nr || seen[e.rid]==j+1){invalid=1; continue;}
                seen[e.rid]=j+1;
                s.reads+=e.reads;
                s.n2+=e.reads>=2;
                if(e.reads<4) continue;
                s.n4++; s.n10+=e.reads>=10; s.n20+=e.reads>=20;
                auto [study,sample,donor]=records[e.rid];
                if(study && studies[study]!=j+1){
                    studies[study]=j+1;
                    first[study]=0;
                    s.studies++;
                }
                if(sample && samples[sample]!=j+1){
                    samples[sample]=j+1; s.samples++;
                    if(study && ++first[study]==2) s.replicated++;
                }
                if(donor && donors[donor]!=j+1){donors[donor]=j+1; s.donors++;}
            }
            output[j]=s;
        }
    }
    return invalid;
}

struct Group {U gid,start,end,core;};
struct Unit {U start,end;};
struct Contrast {U cid,a,b,method,first,last;};
struct Pair {U a,b;};
struct SiteStats {U jid,site,degree,supported,covered,detected,high,profiled; L depth,numerator;};
struct Profile {
    U jid,site,gid,eligible,covered,detected,conditional,high;
    L reads,depth;
    float mean,median,q1,q3;
};
struct Effect {U jid,site,cid,na,nb,positive; double ua,ub,low,high,p;};
struct Sink {
    FILE *f;
    Sink(const char* root,const char* name){
        std::string path=std::string(root)+"/"+name+std::to_string(omp_get_thread_num())+".bin";
        f=fopen(path.c_str(),"wb");
        if(!f) std::abort();
    }
    template<typename T> void write(const T &row){if(fwrite(&row,sizeof(T),1,f)!=1) std::abort();}
    ~Sink(){if(fclose(f)) std::abort();}
};
static float quantile(vector<float>& x,double p){
    double r=p*(x.size()-1);
    size_t i=r;
    return x[i]+(r-i)*(x[std::min(i+1,x.size()-1)]-x[i]);
}
static double bound(double delta,double scale){
    return std::min(1.,2*std::exp(-2*delta*delta/scale));
}
extern "C" double tail(double delta,double scale){return bound(delta,scale);}

extern "C" void reduce_sites(U threads,U nr,const L* off,const Edge* edges,
    const Support *sup,const U *known,U ng,const Group* groups,U nu,const Unit* units,
    const U* members,U nc,const Contrast* contrasts,const Pair* pairs,
    U ns,const U *starts,const U *ids,U role,const char* path){
#pragma omp parallel num_threads(threads)
    {
        vector<L> depth(nr),counts(nr);
        vector<U> touched;
        vector<double> ratios(nu);
        vector<float> values;
        vector<Profile> summaries(ng);
        Sink sites(path,"sites"),profiles(path,"profiles"),effects(path,"effects");
#pragma omp for schedule(dynamic,16)
        for(U i=0;i<ns;i++){
            U begin=starts[i],end=starts[i+1],supported=0;
            bool psi=role==2;
            for(U z=begin;z<end;z++) supported+=sup[ids[z]].n4>=3;
            if(!psi && !supported) continue;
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
                U j=ids[z];
                if(!psi && !known[j] && sup[j].n4<3) continue;
                U high=0,det=0; L num=0;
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
                // Preserve rare local events even when pooled usage is tiny.
                bool profile=psi || (supported>=2 && sup[j].n4>=3 &&
                    (known[j] || (total && num*100>=total) || high>=3));
                sites.write(SiteStats{j,role,end-begin,supported,covered,det,high,profile,total,num});
                if(!profile) continue;
                if(!psi) for(L k=off[j];k<off[j+1];k++) counts[edges[k].rid]=edges[k].reads;
                for(U g=0;g<ng;g++){
                    auto [gid,a,b,core]=groups[g];
                    Profile p{j,role,gid,b-a};
                    values.clear();
                    double sum=0;
                    for(U u=a;u<b;u++){
                        L d=0,x=0;
                        for(U k=units[u].start;k<units[u].end;k++){
                            U r=members[k]; d+=depth[r]; x+=counts[r];
                        }
                        p.detected+=x>=(psi?8:4);
                        if(d<cutoff){ratios[u]=-1; continue;}
                        ratios[u]=double(x)/d; sum+=ratios[u];
                        values.push_back(ratios[u]);
                        p.conditional+=x>=(psi?8:4); p.high+=2*x>=d;
                        p.depth+=d; p.reads+=x;
                    }
                    p.covered=values.size();
                    if(p.covered){
                        p.mean=sum/p.covered;
                        if(core || (p.covered>=2 && p.conditional && p.mean>=.01)){
                            std::sort(values.begin(),values.end());
                            p.median=quantile(values,.5); p.q1=quantile(values,.25); p.q3=quantile(values,.75);
                            profiles.write(p);
                        }
                    }
                    summaries[g]=p;
                }
                for(U ci=0;ci<nc;ci++){
                    auto [cid,a,b,method,first,last]=contrasts[ci];
                    auto &ga=summaries[a], &gb=summaries[b];
                    U na=ga.covered,nb=gb.covered,positive=0;
                    U need=method?3:2;
                    if(na<need || nb<need) continue;
                    double ua=ga.mean,ub=gb.mean;
                    // Descriptive output is sparse. Test screens use the full
                    // prespecified family correction, including screened pairs.
                    if(!method && std::abs(ua-ub)<.10) continue;
                    if(method==1){
                        na=0; ua=ub=0;
                        for(U k=first;k<last;k++){
                            double x=ratios[pairs[k].a],y=ratios[pairs[k].b];
                            if(x<0 || y<0) continue;
                            ua+=x; ub+=y; positive+=x>y; na++;
                        }
                        if(na<need) continue;
                        nb=na; ua/=na; ub/=na;
                    }
                    double delta=ua-ub;
                    double scale=method==1?4./na:(1./na+1./nb);
                    double w=std::sqrt(scale*std::log(40.)/2.);
                    double p=method?bound(delta,scale):-1;
                    effects.write(Effect{j,role,cid,na,nb,positive,ua,ub,
                        method?std::max(-1.,delta-w):NAN,method?std::min(1.,delta+w):NAN,p});
                }
                if(!psi) for(L k=off[j];k<off[j+1];k++) counts[edges[k].rid]=0;
            }
            for(U r:touched){depth[r]=0; counts[r]=0;}
        }
    }
}
