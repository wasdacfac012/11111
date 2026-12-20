#pragma once
#include "closure.hpp"
namespace orientation {
struct Proof{
 struct Entry{Mask seen;L value=INF;};
 vector<Entry> memo;
 Mask need[Max];
 uint64_t key[Max];
 Quote q;
 L best=INF,visits=0,pruned=0,dominated=0,taken=0;
 Seq answer;bool complete=false;
 double end=3.65;
 void update(const Seq&p){
    auto v=eval(p);
    if(v.bill<best)best=v.bill,answer=p;
 }
 void visit(Quote::State &s,Seq &p,uint64_t code){
    if((++visits&255)==0&&sec()>end)throw runtime_error("time");
    if(s.value>=2*best){++pruned;return;}
    int t=p.size();
    if(t==n){assert(2*eval(p).bill==s.value);update(p);return;}
    auto &e=memo[code&(memo.size()-1)];
    if(s.seen==e.seen&&s.value>=e.value){++dominated;return;}
    e={s.seen,s.value};
    int due[Max]{},last=n-1;
    for(int j=0;j<n;j++)if(!s.seen[j])++due[Hi[j]];
    for(int i=t,k=t;i<n;i++)if((k+=due[i])>i){last=i;break;}
    vector<pair<L,int>> steps;
    for(int i=0;i<n;i++)if(!s.seen[i]&&Lo[i]<=t&&Hi[i]>=t&&Hi[i]<=last&&(need[i]&~s.seen).none()){
       if(s.value+s.inc[i]>=2*best){++pruned;continue;}
       steps.emplace_back(s.inc[i],i);
    }
    sort(steps.begin(),steps.end());
    for(auto [a,i]:steps){
       if(s.value+a>=2*best)break;
       p.push_back(i);s.seen.set(i);s.value+=a;++taken;
       for(int j=0;j<n;j++)if(!s.seen[j])s.inc[j]+=q.add[j][i]-q.D[j][i];
       visit(s,p,code^key[i]);
       for(int j=0;j<n;j++)if(!s.seen[j])s.inc[j]-=q.add[j][i]-q.D[j][i];
       s.value-=a;s.seen.reset(i);p.pop_back();
    }
 }
 void run(bool useFlow,int mode=2){
    q.setup(useFlow);
    for(int i=0;i<3;i++)update(q.construct(i));
    cerr<<"smith="<<q.smith/2<<" lb2="<<q.base<<" gain2="<<q.gain<<" links="<<q.links<<" active="<<q.active<<" construct="<<best<<" cut_sec="<<sec();
    if(best==INF)return;
    if(2*best==q.base){complete=true;return;}
    if(!mode||sec()>end)return;
    if(mode==2)q.directions();
    mt19937_64 rng(142323019);
    for(int i=0;i<n;i++){
       key[i]=rng();need[i]=q.past[i];
       for(int j=0;j<n;j++)if(i!=j&&q.base+q.forced[i][j]>=2*best)need[i].set(j);
    }
    memo.resize(1<<18);Seq p;Quote::State first;first.start(q);
    try{visit(first,p,0);complete=true;}catch(const runtime_error&){}
 }
};
}
