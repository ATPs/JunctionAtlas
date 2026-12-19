// Sparse unit means include zeros. Only compute medians for retained groups.
#include "reduce.cpp"
struct Abundance {
    U jid,gid,eligible,detected;
    L reads;
    double mean_jpm,median_jpm,weight;
    // CID zero is valid. A zero comparator size denotes no positive contrast.
    U contrast_cid,other_eligible,other_detected;
    double specificity;
};
struct Breadth {
    U jid,rid,eligible_runs,strong_runs,strong_studies,strong_groups;
    double peak_jpm;
};
struct Change {
    U jid,cid,n_a,n_b;
    double jpm_a,jpm_b,weight;
};

extern "C" void abundance(U threads,U n,U nr,const L *off,const Edge *edges,
    const Record *records,const U *stranded,const L *library,U ng,const Group *groups,U nu,const Unit *units,
    const U *members,U nc,const Contrast *contrasts,const U *bucket,const U *category,
    const char *path){
    vector<L> depth(nu);
    vector<U> eligible(ng), group(nu);
    vector<vector<U>> reverse(nr), comparisons(ng);
    for(U g=0;g<ng;g++){
        for(U u=groups[g].start;u<groups[g].end;u++){
            group[u]=g;
            auto unit=units[u];
            for(U k=unit.start;k<unit.end;k++) depth[u]+=library[members[k]];
            if(depth[u]<100000) continue;
            eligible[g]++;
            for(U k=unit.start;k<unit.end;k++) reverse[members[k]].push_back(u);
        }
    }
    for(U i=0;i<nc;i++){
        auto c=contrasts[i];
        if(std::min(eligible[c.a],eligible[c.b])<2) continue;
        comparisons[c.a].push_back(i);
        comparisons[c.b].push_back(i);
    }
#pragma omp parallel num_threads(threads)
    {
        vector<U> seen(nr+1);
        Sink breadth(path,"abundance_breadth"),profiles(path,"abundance"),changes(path,"abundance_changes");
        vector<L> counts(nu);
        vector<U> touched,active;
        vector<double> values;
        vector<Abundance> agg(ng);
#pragma omp for schedule(dynamic,256)
        for(U j=0;j<n;j++){
            if(!stranded[j]) continue;
            Breadth bth{j};
            for(L k=off[j];k<off[j+1];k++){
                auto e=edges[k];
                if(e.reads>=4 && library[e.rid]>=100000){
                    double jpm=1e6*e.reads/library[e.rid];
                    bth.eligible_runs++;
                    if(jpm>bth.peak_jpm || (jpm==bth.peak_jpm && e.rid<bth.rid)){
                        bth.peak_jpm=jpm;
                        bth.rid=e.rid;
                    }
                    if(jpm>=10){
                        bth.strong_runs++;
                        U study=records[e.rid].study;
                        if(study && seen[study]!=j+1){
                            seen[study]=j+1;
                            bth.strong_studies++;
                        }
                    }
                }
                for(auto u:reverse[e.rid]){
                    if(!counts[u]) touched.push_back(u);
                    counts[u]+=e.reads;
                }
            }
            for(auto u:touched){
                auto g=group[u];
                auto &p=agg[g];
                if(!p.reads) active.push_back(g);
                p.reads+=counts[u];
                p.detected+=counts[u]>=4;
                p.mean_jpm+=1e6*counts[u]/depth[u];
            }
            for(auto g:active) agg[g].mean_jpm/=eligible[g];
            U best[5]={};
            Change top[7]={};
            for(auto g:active){
                auto &p=agg[g];
                if(p.reads<4) continue;
                p.weight=p.mean_jpm*(1+std::min(p.detected,5u));
                auto &b=best[bucket[g]];
                if(!b || p.weight>agg[b-1].weight ||
                   (p.weight==agg[b-1].weight && g<b-1)) b=g+1;
                if(p.detected<2) continue;
                bth.strong_groups+=p.mean_jpm>=10;
                for(auto i:comparisons[g]){
                    auto c=contrasts[i];
                    double a=agg[c.a].mean_jpm,b=agg[c.b].mean_jpm;
                    // Only visit from the higher arm. Prefer repeat detection and large ratios.
                    if((g==c.a && a<=b)||(g==c.b && b<=a)) continue;
                    // Rank-specific evidence must come from this same group.
                    U h = g==c.a ? c.b : c.a;
                    double gap = double(p.detected)/eligible[g] -
                                 double(agg[h].detected)/eligible[h];
                    double strength = gap * std::min(1.,std::min(eligible[g],eligible[h])/8.);
                    if(strength>p.specificity ||
                       (strength>0 && strength==p.specificity && c.cid<p.contrast_cid)){
                        p.contrast_cid=c.cid;
                        p.other_eligible=eligible[h];
                        p.other_detected=agg[h].detected;
                        p.specificity=strength;
                    }
                    double w=std::abs(a-b)/(1+std::min(a,b)) *
                             std::min(5u,p.detected)*std::min(5u,std::min(eligible[c.a],eligible[c.b]));
                    auto &t=top[category[i]];
                    if(w>t.weight || (w==t.weight && c.cid<t.cid))
                        t={j,c.cid,eligible[c.a],eligible[c.b],a,b,w};
                }
            }
            if(bth.eligible_runs || bth.strong_groups) breadth.write(bth);
            for(auto b:best) if(b){
                U g=b-1;
                auto &p=agg[g];
                values.clear();
                for(U u=groups[g].start;u<groups[g].end;u++)
                    if(depth[u]>=100000) values.push_back(1e6*counts[u]/depth[u]);
                auto mid=values.begin()+values.size()/2;
                std::nth_element(values.begin(),mid,values.end());
                p.median_jpm=values.size()%2 ? *mid : (*mid+*std::max_element(values.begin(),mid))/2;
                p.jid=j; p.gid=groups[g].gid; p.eligible=eligible[g];
                profiles.write(p);
            }
            for(auto &t:top) if(t.weight>0) changes.write(t);
            for(auto g:active) agg[g]={};
            for(auto u:touched) counts[u]=0;
            active.clear(); touched.clear();
        }
    }
}
