#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <fstream>
#include <numeric>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;
using Byte = uint8_t;
const bool trace = getenv("RIVULET_TRACE") != nullptr;

// Codes use A,C,G,T = 0,1,2,3 in most-significant to least-significant
// order. Code 64 marks an incomplete alphabet triplet, e.g. one with N.
constexpr int TAA=48,TAG=50,TGA=56,ATG=14,GTG=46,TTG=62;
inline bool start(int c){return c==ATG||c==GTG||c==TTG;}
inline bool rare_start(int x){return x==12||x==13||x==15||x==30;} // ATA, ATC, ATT, CTG
inline bool stop(int c,int sense=0){return c==TAA||(c!=sense&&(c==TAG||c==TGA));}
inline int reverse_word(int x,int n){
    int y=0;
    for(int i=0;i<n;i++){y=4*y+3-(x&3);x>>=2;}
    return y;
}
struct Gene{
    int l,r; // half-open in the original contig
    bool rev,open5,open3;
    float score;
    int size()const{return r-l;}
};
struct Contig{
    string name;
    vector<Byte> seq,tri[2];
    int n=0,bin=0;
    vector<Gene> calls;
    const Byte* bases(bool rev) const {return tri[rev].data();}
    int three(const Gene&g) const{return g.rev?n-g.l:g.r;}
    Gene gene(int s,int a,int b,bool partial,float val) const{
        return {s?n-b:a,s?n-a:b,bool(s),a<3,partial,val};
    }
};
vector<Contig> readfile(const char* path){
    ifstream in(path,ios::binary|ios::ate);
    if(!in) return {};
    size_t size=in.tellg();
    string raw(size,'\0');
    in.seekg(0);
    if(!in.read(raw.data(),size))return {};
    vector<Contig> cs;
    Byte x[256];
    fill_n(x,256,4);
    x['A']=x['a']=0;x['C']=x['c']=1;x['G']=x['g']=2;x['T']=x['t']=3;
    for(size_t i=raw.find('>');i!=string::npos;){
        size_t from=raw.find_first_not_of(" \t",i+1);
        size_t end=raw.find_first_of(" \t\r\n",from);
        size_t a=raw.find_first_of("\r\n",end);
        if(a==string::npos)break;
        i=raw.find('>',a);
        size_t b=i==string::npos?size:i;
        cs.emplace_back();
        auto &c=cs.back();
        c.name=raw.substr(from,end-from);
        c.seq.resize(b-a);
        size_t k=0;
        for(size_t j=a;j<b;j++){
            unsigned char ch=raw[j];
            if(ch>32)c.seq[k++]=x[ch];
        }
        c.seq.resize(k);
        c.n=k;
        for(auto&v:c.tri)v.resize(k+4);
    }
    return cs;
}
// Independent pieces for work scheduling. A CDS belongs to the piece containing
// the first base of its stop triplet on the strand being read.
struct Piece{
    Contig* c;
    int a,b;
    int begin(int rev)const{return rev?c->n-b:a;}
    int end(int rev)const{return rev?c->n-a:b;}
    void encode()const{
        auto *x=c->seq.data();
        auto *f=c->tri[0].data(),*r=c->tri[1].data();
        for(int i=a;i<min(b,c->n-2);i++){
            int z=(x[i]<<4)+(x[i+1]<<2)+x[i+2];
            int y=(x[i+2]<<4)+(x[i+1]<<2)+x[i];
            bool unknown=(x[i]|x[i+1]|x[i+2])>=4;
            f[i]=unknown?64:z;
            r[c->n-3-i]=unknown?64:63-y;
        }
    }
};
using Profile=array<float,256>;
struct Sample{
    Profile counts{};
    double gc=0;
    void add(const Piece&p){
        auto v=p.c->bases(false);
        for(int i=p.a;i<min(p.b,p.c->n-3);i++){
            if(v[i]<64&&v[i+1]<64)++counts[4*v[i]+(v[i+1]&3)];
        }
    }
    void normalize(){
        gc=0;
        double tot=accumulate(counts.begin(),counts.end(),0.);
        for(int k=0;k<256;k++){
            int r=reverse_word(k,4);
            if(r>=k)counts[k]=counts[r]=.5*(counts[k]+counts[r]);
            if(k/64==1||k/64==2)gc+=counts[k];
        }
        gc=(gc+.5)/(tot+1.);
    }
};
// Length-weighted multinomial clustering of reverse-complement pooled words.
int partition_input(vector<Contig>&cs,int64_t n){
    if(cs.size()<16||n<320000||n>int64_t(cs.size())*60000)return 1;
    vector<Sample> samples(cs.size());
    #pragma omp parallel for schedule(static)
    for(int i=0;i<int(cs.size());i++){
        auto &s=samples[i];
        s.add({&cs[i],0,cs[i].n});
        s.normalize();
    }
    vector<int> idx(cs.size());
    iota(idx.begin(),idx.end(),0);
    sort(idx.begin(),idx.end(),[&](int i,int j){return samples[i].gc<samples[j].gc;});
    double span=samples[idx[9*idx.size()/10]].gc-samples[idx[idx.size()/10]].gc;
    bool short_input=n<3000LL*int64_t(cs.size());
    int k=short_input ? min<int>(16,n/560000) : min<int>(9,n/1700000);
    if(k<2&&span>.095&&n>=650000)k=2;
    if(k<2||span<.065)return 1;
    int64_t q=0;
    for(int i:idx){
        cs[i].bin=min<int>(k-1,(q+cs[i].n/2)*k/n);
        q+=cs[i].n;
    }
    vector<Profile> models(k);
    vector<int64_t> size(k);
    for(int round=0;round<9;round++){
        fill(models.begin(),models.end(),Profile{});
        fill(size.begin(),size.end(),0);
        for(size_t i=0;i<cs.size();i++){
            int b=cs[i].bin;
            size[b]+=cs[i].n;
            for(int x=0;x<256;x++)models[b][x]+=samples[i].counts[x];
        }
        for(auto &v:models){
            double z=accumulate(v.begin(),v.end(),256.);
            for(auto &x:v)x=log((x+1)/z);
        }
        int changed=0;
        #pragma omp parallel for reduction(+:changed) schedule(static)
        for(int i=0;i<int(cs.size());i++){
            int b=0;
            float best=-1e30;
            for(int j=0;j<k;j++){
                if(size[j]<min<int64_t>(205000,n/(3*k)))continue;
                float s=0;
                #pragma omp simd reduction(+:s)
                for(int x=0;x<256;x++)s+=samples[i].counts[x]*models[j][x];
                if(s>best)b=j,best=s;
            }
            changed+=cs[i].bin!=b;
            cs[i].bin=b;
        }
        if(!changed)break;
    }
    vector<int> map(k,-1);
    int used=0;
    for(auto &c:cs){
        int &b=map[c.bin];
        if(b<0)b=used++;
        c.bin=b;
    }
    return used;
}
