#pragma once
#include "dna.hpp"
struct Counts{
    int pair[4096]={};
    void add(const Byte *v,int left,int right){
        for(int i=left;i+5<right;i+=3)++pair[v[i]*64+v[i+3]];
    }
    void merge(const Counts&b){
        for(int j=0;j<4096;j++)pair[j]+=b.pair[j];
    }
};
// Scan all three stop sets together. Count extra covered bases only
// where no long standard-code interval on either strand already covers
// the sample. This discounts extra length from overlapping wrong frames.
struct Survey{
    int n=0;
    Counts bg;
    int bases[3]={},extra[3]={},spans[3]={},bridges[3]={};
    void add(const Piece &p){
        constexpr int stride=30;
        int len=p.b-p.a;
        n+=len;
        auto &c=*p.c;
        auto w=c.bases(false);
        for(int j=p.a;j<min(c.n-5,p.b);j++)
            if(w[j]<64&&w[j+3]<64)++bg.pair[w[j]*64+w[j+3]];
        vector<Byte> cover(len/stride+3);
        int limit=min(540,max(222,55*len/100));
        for(int s=0;s<2;s++){
            auto v=c.bases(s);
            int lo=p.begin(s),hi=p.end(s);
            for(int f=lo;f<lo+3&&f+2<hi;f++){
                int a[3]={f,f,f},count[3]={};
                int e=hi-(hi-f)%3;
                auto enter=[&](int j,int k){
                    int l=a[k];
                    if(j-l>=limit){
                        if(l!=f)while(l<j&&!start(v[l]))l+=3;
                        int d=j-l;
                        if(d>=limit-75){
                            spans[k]+=d;
                            bridges[k]+=count[k];
                            int x=s?hi-j:l-lo;
                            for(int t=x/stride;t<(x+d)/stride;t++)cover[t]|=1<<k;
                        }
                    }
                    count[k]=0;
                    a[k]=j+3;
                };
                for(int j=f;j<e;j+=3){
                    int x=v[j];
                    if(x!=64&&!stop(x))continue;
                    enter(j,0);
                    if(x!=TGA)enter(j,1);else if(j-a[1]>=126)++count[1];
                    if(x!=TAG)enter(j,2);else if(j-a[2]>=126)++count[2];
                }
                for(int k=0;k<3;k++)enter(e,k);
            }
        }
        for(int v:cover){
            for(int k=0;k<3;k++)if((v>>k)&1){
                bases[k]+=stride;
                if(!(v&1))extra[k]+=stride;
            }
        }
    }
    void merge(const Survey&b){
        bg.merge(b.bg);n+=b.n;
        for(int k=0;k<3;k++){
            bases[k]+=b.bases[k];extra[k]+=b.extra[k];spans[k]+=b.spans[k];bridges[k]+=b.bridges[k];
        }
    }
    double gc()const{
        double gc=0,tot=0;
        for(int k=0;k<4096;k++){
            tot+=bg.pair[k];
            if(k/1024==1||k/1024==2)gc+=bg.pair[k];
        }
        return (gc+.5)/(tot+1.);
    }
    int choose()const{
        if(trace)fprintf(stderr,"n=%d gc=%.3f cover %.3f | noTGA +%.3f x%.2f %d | noTAG +%.3f x%.2f %d\n",n,gc(),bases[0]/double(n),extra[1]/double(n),spans[1]/double(n),bridges[1],extra[2]/double(n),spans[2]/double(n),bridges[2]);
        int k=extra[1]>extra[2]?1:2;
        double threshold = .12 + max(0.,gc()-.39)*.52;
        if(n>15000 && extra[k]>threshold*n && extra[k]>1.65*extra[3-k]+.016*n
                    && bridges[k]>spans[k]/1700+3)
            return k==1 ? TGA : TAG;
        return 0;
    }
};
struct Model{
    float w[4096]={};
    float prior[64]={},strand[64]={},relaxed[64]={};
    double gc;
    int sense;
    bool phage;
    static void phase_prior(double gc,float*prior){
        // Weak prior for recognising coding phase in ambiguous long ORFs.
        double g2=.385+.35*(gc-.50);
        double g3=clamp(.50+1.80*(gc-.50),gc-.17,gc+.19);
        double g[]={3*gc-g2-g3,g2,g3};
        double a[]={.60,.52,.49},b[]={.62,.43,.49};
        for(int k=0;k<64;k++){
            double x=1.;
            for(int r=0;r<3;r++){
                int q=(k>>(4-2*r))&3;
                double h=clamp(g[r],.05,.95);
                x*=q==0?(1-h)*a[r]:q==1?h*(1-b[r]):q==2?h*b[r]:(1-h)*(1-a[r]);
                x/=max(.01,.5*((q==0||q==3)?1-gc:gc));
            }
            prior[k]=log(x);
        }
    }
    void setup(const Survey&t,bool viral){
        gc=t.gc();phage=viral;
        sense=t.choose();
        phase_prior(gc,prior);
        phase_prior(.5*gc+.25,relaxed);
        for(int k=0;k<64;k++)strand[k]=prior[k]-prior[reverse_word(k,3)];
    }
    // Start from a product of single-codon enrichment ratios. Estimate
    // the residual dependence using observed versus expected pair counts.
    // Short viral inputs get a smaller dependence term.
    void fit(const Survey&t,const Counts&c){
        double u[64]={},mono[64]={},expbg[4096],seed=0,total=0;
        for(int k=0;k<4096;k++){
            int z=t.bg.pair[k]+t.bg.pair[reverse_word(k,6)];
            expbg[k]=z;
            total+=z;
            u[k/64]+=z;
            seed+=c.pair[k];mono[k/64]+=c.pair[k];
        }
        double ratio[64];
        for(int k=0;k<64;k++){
            double prob=(u[k]+1)/(total+64);
            double pr=exp(prior[k]);
            ratio[k]=(mono[k]+prob*220*pr+.2)/((seed+220+12.8)*prob);
        }
        for(int k=0;k<4096;k++){
            int i=k/64,j=k%64;
            double a=ratio[i],b=ratio[j];
            double obs=c.pair[k],ex=(expbg[k]+.5)*(seed+.5)/(total+2048);
            double r=(obs+10.*a*b)/(ex+10.);
            double dependence=phage?.53:1.0;
            w[k]=clamp(.53*log(a*b)+dependence*log(r/(a*b))+.022,-1.1,1.);
        }
        if(trace)fprintf(stderr,"seed=%d sense=%d\n",int(seed),sense);
    }
};
// The upstream stop is looked up across a piece boundary. Only the piece
// touching the actual three-prime edge emits a truncated end.
struct Orf{
    int begin,end;
    bool rev,partial;
};
struct Part{
    vector<Orf> orfs;
    vector<Gene> candidates;
    void collect(const Piece&p,const Model&m,Counts&seed){
        auto &c=*p.c;
        int minseed=min(m.phage?395:550,max(225,c.n/2));
        for(int s=0;s<2;s++){
            auto v=c.bases(s);
            auto is_break=[&](int i){return v[i]==64||stop(v[i],m.sense);};
            for(int f=p.begin(s);f<p.begin(s)+3;f++){
                int a=f;
                while(a>=3&&!is_break(a-3))a-=3;
                auto close=[&](int j,bool partial){
                    int b=j+(partial?0:3);
                    if(b-a<75)return;
                    int x=a;
                    if(a>=3){
                        while(x+75<=b && !start(v[x])){
                            if(!m.phage && b-x>=270 && rare_start(v[x]))break;
                            x+=3;
                        }
                    }
                    if(x+75>b)return;
                    orfs.push_back({x,b,bool(s),partial});
                    if(j-x<minseed-45)return;
                    if(m.gc>.42){
                        float score=0,diff=0;
                        for(int u=x;u<j;u+=3){
                            score+=m.prior[v[u]];
                            diff+=m.strand[v[u]];
                        }
                        if(score<0 || (m.gc>.50&&diff<0))return;
                    }
                    seed.add(v,x+3,j);
                };
                int i=f;
                int hi=min(p.end(s),c.n-2);
                for(;i<hi;i+=3)if(is_break(i)){
                    if(v[i]!=64)close(i,false);
                    a=i+3;
                }
                if(p.end(s)==c.n && i<=c.n)close(i,true);
            }
        }
    }
};
