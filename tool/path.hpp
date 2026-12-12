#pragma once
#include "start.hpp"

// One backward pass per ORF scores all its possible starts. The cumulative
// sums exclude both the putative start and the terminal stop.
void enumerate(const Piece &p, Part &pt, const Model &m, const Starts &sm) {
    const auto &c = *p.c;
    auto &out = pt.candidates;
    const float weak = m.phage ? clamp(.032-.032*m.gc, .008, .016)
                               : clamp(.023-.030*m.gc, .004, .016);
    const float phase_credit = clamp(.026-.028*m.gc, .007, .019);
    for (auto o : pt.orfs) {
        auto v = c.bases(o.rev);
        float cum = 0, phase = 0;
        int last = o.end - (o.partial ? 3 : 6);
        bool canonical = false;
        for (int i = last-3; i >= o.begin; i -= 3) {
            int x = v[i], len = o.end-i;
            bool edge = i < 3;
            bool rare = rare_start(x) && !canonical && !m.phage && len >= 270;
            int minimum = edge ? 90 : o.partial ? 75 : m.phage ? 81 : 96;
            if ((start(x) || edge || rare) && len >= minimum) {
                if (start(x) && len >= 156) canonical = true;
                float init = edge ? 0 : sm.score(v,i)*(m.phage ? 1.f : 1.35f);
                if (!edge && o.begin < 3 && i < 130) init += 2.3f;
                float prior;
                if (edge) prior = o.partial ? 1.5f : 3.75f;
                else if (o.partial) prior = 4.8f;
                else if (m.phage) prior = 6.25f + .017f*max(0,120-len);
                else prior = 9.1f + .050f*max(0,190-len);

                // Two less specific alternatives trade fit for a fixed
                // penalty. Long ORFs with atypical usage can still compete.
                float coding = max(cum, (m.phage ? .18f : .43f)*cum
                                         + weak*len - (m.phage ? 1.35f : 3.1f));
                if (!m.phage && len > 240)
                    coding = max(coding, .75f*phase + .25f*cum + phase_credit*len - 4.5f);
                float val = coding + init - prior;
                if (m.phage && !edge && !o.partial) {
                    int affinity = binding(v,i);
                    if (affinity >= 5) val += .42f*(affinity-4);
                }
                if (val > -6.7f) out.push_back(c.gene(o.rev,i,o.end,o.partial,val));
            }
            phase += m.relaxed[x];
            cum += m.w[x*64+v[i+3]];
        }
    }
}

float junction(const Gene&a,const Gene&b,bool phage){
    int d=b.l-a.r;
    bool same=(a.rev==b.rev);
    if(d<0&&(b.l<=a.l||a.r>=b.r||d*2 < -min(a.size(),b.size())))return -1e6;
    if(same){
        float bonus=d==-4?3.65f:d==-1?3.4f:d<6?2.15f:d<18?1.45f:d<46?.85f:0.f;
        if(d< -5)bonus-=1.35f+.10f*(-5-d);
        if(phage)bonus+=d<50?1.15f:.8f;
        return bonus;
    }
    float penalty=phage?1.95f:0;
    if(a.rev&&d<22)penalty+=(22-d)*.086f;
    if(d<0)penalty+=1.0f-.115f*d;
    return -penalty;
}

// Dynamic programming over intervals. Farther than the interaction window
// keep a prefix maximum. Nearby predecessors get a pair-specific edge score.
void select_genes(Contig &c,const Model &m,vector<Gene>&a){
    sort(a.begin(),a.end(),[](const Gene&x,const Gene&y){return x.r<y.r||(x.r==y.r&&x.l<y.l);});
    int k=a.size();
    vector<double> dp(k+1);
    vector<int> prev(k+1),best(k+1);
    for(int i=1;i<=k;i++){
        const Gene&g=a[i-1];
        double opt=0;
        int p=0;
        int j=upper_bound(a.begin(),a.begin()+i-1,g.l+90,[](int r,const Gene&z){return r<z.r;})-a.begin();
        int limit=g.l-(m.phage?160:64);
        for(;j>0&&a[j-1].r>=limit;j--){
            double z=dp[j]+junction(a[j-1],g,m.phage);
            if(z>opt)opt=z,p=j;
        }
        if(dp[best[j]]>opt)opt=dp[best[j]],p=best[j];
        dp[i]=opt+g.score;prev[i]=p;
        best[i]=dp[i]>dp[best[i-1]]?i:best[i-1];
    }
    c.calls.clear();
    for(int i=best[k];i;i=prev[i])c.calls.push_back(a[i-1]);
    reverse(c.calls.begin(),c.calls.end());
}

// An out-of-frame protein encoded inside a longer one cannot win the interval
// search. Look for independent translation signals in compact viral operons.
// Codon composition is unreliable for these doubly constrained sequences.
void find_embedded(Contig&c,const Starts&sm,const vector<Part>&parts,int lo,int hi){
    if(c.calls.empty())return;
    bool one_strand=true;
    for(auto &g:c.calls)if(g.rev!=c.calls.front().rev)one_strand=false;
    float compact=one_strand?clamp(1.f-c.n/22000.f,0.f,1.f):0;
    vector<Gene> extra;
    for(int h=lo;h<hi;h++)for(auto&o:parts[h].orfs){
        if(o.partial||o.end-o.begin<120)continue;
        const Byte*v=c.bases(o.rev);
        Gene best{};
        for(int p=o.begin;p<=o.end-120;p+=3){
            if(v[p]!=ATG||p<12)continue;
            int aff=binding(v,p);
            if(aff<3||(!compact&&aff<6))continue;
            float signal=sm.score(v,p);
            if(signal<3)continue;
            Gene g=c.gene(o.rev,p,o.end,false,signal);
            int near=1000000,partners=0,overlap=0;
            for(auto&a:c.calls){
                int n=min(g.r,a.r)-max(g.l,a.l);
                if(n<12)continue;
                if(a.rev!=g.rev||c.three(a)==o.end){partners=-1;break;}
                near=min(near,abs(c.three(a)-o.end));
                ++partners;
                overlap+=n;
            }
            if(partners<1||overlap<g.size()/2)continue;
            float support=signal+.003f*min(300,g.size())+.35f*(aff-5);
            support+=compact*(1.35f+(partners>1?3.7f:3.0f*max(0.f,1.f-near/15.f)));
            support-=one_strand?6.55f:8.15f;
            if(support>best.score)g.score=support,best=g;
        }
        if(best.score>0)extra.push_back(best);
    }
    c.calls.insert(c.calls.end(),extra.begin(),extra.end());
    sort(c.calls.begin(),c.calls.end(),[](auto&a,auto&b){return a.l<b.l;});
}
