#pragma once
#include "stats.hpp"

// Rounded binding strength for an upstream 6-mer against AGGAGG. The
// initiation model learns a log odds for each strength class from this bin.
struct Binding {
    Byte score[4096]={};
    Binding(){
        for(int x=0;x<4096;x++){
            int best=0,run=0;
            for(int j=0;j<6;j++){
                int q=x>>(10-2*j)&3;
                int val=q==(j%3==0?0:2)?4:(j%3==0&&q==2?-2:-6);
                run=max(0,run+val);
                best=max(best,run);
            }
            score[x]=best;
        }
    }
    int operator()(const Byte*v,int i) const {
        int best=0;
        for(int d=8;d<=min(i,18);d++){
            if(v[i-d]==64||v[i-d+3]==64)continue;
            int s=score[64*v[i-d]+v[i-d+3]];
            best=max(best,s-max(0,abs(d-12)-1));
        }
        return max(0,(best-6)/2);
    }
};
const Binding binding;
static int start_type(int x){
    return x==ATG?0:x==GTG?1:x==TTG?2:3;
}
inline float initial_score(const Byte*v,int p){
    return (v[p]==ATG?1.55f:v[p]==GTG?-.18f:-.83f)+.51f*binding(v,p);
}
struct Sites{
    int count=0,sd[10]={},pwm[45][4]={},type[4]={};
    void add(const Byte*v,int i){
        count++;
        sd[binding(v,i)]++;
        type[start_type(v[i])]++;
        for(int j=0;j<45;j++){
            int k=v[i-32+j];
            if(k<64)pwm[j][k>>4]++;
        }
    }
    void merge(const Sites&b){
        count+=b.count;
        for(int i=0;i<10;i++)sd[i]+=b.sd[i];
        for(int i=0;i<4;i++)type[i]+=b.type[i];
        for(int i=0;i<45;i++)for(int j=0;j<4;j++)pwm[i][j]+=b.pwm[i][j];
    }
};
struct Training{
    Sites pos,neg;
    Counts pairs;
    // Use the best provisional initiation site for each strong reading
    // frame. Controls in its interior cycle through all phases (43 mod 3).
    void learn(const Piece&p,const Part&part,const Model&m){
        auto &c=*p.c;
        for(auto &o:part.orfs){
            int end=o.end-(o.partial?0:3);
            if(end-o.begin<(m.phage?147:210))continue;
            auto v=c.bases(o.rev);
            float best=-1e5,sum=0,body=0;
            int at=-1;
            for(int i=end-6;i>=o.begin;i-=3){
                int x=v[i];
                if(i<3||start(x)){
                    float bonus=i<3?3.f:initial_score(v,i);
                    float val=sum+bonus;
                    if(val>best)best=val,at=i,body=sum;
                }
                sum+=m.w[64*x+v[i+3]];
            }
            if(at<0||body<(m.phage?5:10)||end-at<(m.phage?138:192))continue;
            pairs.add(v,at+3,end);
            if(at<32)continue;
            pos.add(v,at);
            for(int i=at+42;i<min(at+400,end-13);i+=43)neg.add(v,i);
        }
    }
    void merge(const Training&t){
        pos.merge(t.pos);neg.merge(t.neg);pairs.merge(t.pairs);
    }
};
struct Starts{
    float codon[4],sd[10],pwm[45][4]={};
    void fit(const Training&t,const Survey&data){
        auto &p=t.pos,&q=t.neg;
        double n=p.count,z=q.count;
        int trip[64]={};
        for(int x=0;x<4096;x++){
            trip[x>>6]+=data.bg.pair[x];
            trip[reverse_word(x&63,3)]+=data.bg.pair[x];
        }
        int code[]={ATG,GTG,TTG};
        double freq[]={.816,.11,.074};
        for(int i=0;i<3;i++){
            double rate=(p.type[i]+50*freq[i])/(n+50);
            double bg=(trip[code[i]]+1.)/(2*data.n+64);
            codon[i]=clamp(log(rate/bg)-2.15,-1.85,2.0);
        }
        codon[3]=-3.65;
        // Pooling nearby strength classes makes the rare high-affinity tail less noisy.
        for(int i=0;i<10;i++){
            double a=0,b=0;
            for(int j=0;j<10;j++){
                double weight=i==j?1:abs(i-j)==1?.40:abs(i-j)==2?.07:0;
                a+=weight*p.sd[j];b+=weight*q.sd[j];
            }
            double prior=exp(.65*i-.5);
            double null=(b+.65)/(z+2.);
            double logratio=log((a+prior*(15*null+.07))/(null*(n+15)+.07));
            sd[i]=clamp(logratio,-1.45,6.0);
            if(i)sd[i]=max(sd[i],sd[i-1]+.08f);
        }
        for(int i=0;i<10;i++)
            sd[i]=sd[i]*.82f+.18f*(.64f*i-.3f);
        // The start triplet has its own model. Downweight positions that
        // already contributed to the binding score.
        for(int j=0;j<45;j++){
            int d=j-32;
            if(d>=0&&d<3)continue;
            for(int b=0;b<4;b++){
                double bg=(q.pwm[j][b]+5.)/(z+20.);
                double s=log((p.pwm[j][b]/bg+50.)/(n+50));
                double power=d<-16?.54:d<=-6?.18:d<0?.63:.64;
                pwm[j][b]=power*clamp(s,-1.25,1.3);
            }
        }
        if(trace){
            fprintf(stderr,"starts %d codon %5.2f %5.2f %5.2f sd",p.count,codon[0],codon[1],codon[2]);
            for(float f:sd)fprintf(stderr," %.2f",f);
            fprintf(stderr,"\n");
        }
    }
    float context(const Byte*v,int i)const{
        float a=0;
        for(int j=max(0,32-i);j<45;j++)a+=pwm[j][(v[i-32+j]>>4)&3];
        return clamp(a,-2.8f,3.8f);
    }
    float score(const Byte*v,int i)const{
        return codon[start_type(v[i])]+sd[binding(v,i)]+context(v,i);
    }
};
