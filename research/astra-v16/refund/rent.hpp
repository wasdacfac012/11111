#pragma once
#include "../src/io.hpp"
namespace routing::recover {
using I=long long;
using W=__int128_t;
constexpr I unit=1024;
struct Flow{int j;I flow;};
struct Rent{
 I d[Max]{}, initial[Max]{}, peak[Max]{}, fixed[Max]{}, normal[Max][Max]{};
 vector<Flow> out[Max];
 I root=0;
 I slot[Max][Max]{},edge[Max][Max]{};
 bool usable(int i,int j)const{
    if(i==n)return j<n && Lo[j]==0 && pre[j].empty();
    if(j==n)return Hi[i]==n-1 && post[i].empty();
    if(i==j||preds[i][j]||Lo[i]+1>Hi[j]||Lo[j]>Hi[i]+1)return false;
    return !(succs[i]&preds[j]).any();
 }
 void init(){
    I before=0;
    W z=W(fixedBill)*unit;
    for(int i=0;i<n;i++){
       d[i]=job[i].tok+4*job[i].fee;
       z-=W(4*unit)*before*job[i].fee;before+=job[i].fee;
       initial[i]=job[i].fee*unit;
       for(int j:post[i])if(!(succs[i]&preds[j]).any())out[i].push_back({j,0});
    }
    // Coordinate ascent on a quadratic dual. Any nonnegative flow is legal.
    for(int t=0;t<36;t++){
       bool changed=false;
       for(int k=0;k<n;k++){
          int i=topo[(t&1)?n-1-k:k];
          for(auto &[j,f]:out[i]){
             I a=d[i]*initial[j]-d[j]*initial[i];
             I delta=max(-f,a/(d[i]+d[j]));
             if(delta){initial[i]+=delta;initial[j]-=delta;f+=delta;changed=true;}
          }
       }
       if(!changed)break;
    }
    for(int i=0;i<n;i++){
       peak[i]=job[i].fee*unit;
       for(auto [j,f]:out[i]){peak[i]+=f;z+=W(f)*d[i];}
       for(int j=0;j<i;j++)z+=min(d[j]*initial[i],d[i]*initial[j]);
    }
    assert(z>=0&&z<LLONG_MAX);root=I(z);
    for(int i=0;i<n;i++){
       vector<I> free;
       for(int j=0;j<n;j++)if(i!=j&&!preds[i][j]){
          I a=normal[i][j]=max(0LL,d[i]*initial[j]-d[j]*peak[i]);
          if(succs[i][j])fixed[i]+=a;else free.push_back(a);
       }
       sort(free.begin(),free.end());partial_sum(free.begin(),free.end(),free.begin());
       for(int t=Lo[i];t<=Hi[i];t++){
          int miss=n-t-1-int(succs[i].count());
          assert(0<=miss&&miss<=(int)free.size());
          slot[t][i]=fixed[i]+(miss?free[miss-1]:0);
       }
       edge[n][i]=slot[0][i];
       for(int j=0;j<n;j++)if(usable(j,i)){
          edge[j][i]=fixed[i];
          for(int k:post[j])if(!succs[i][k]&&k!=i)edge[j][i]+=normal[i][k];
       }
    }
 }
};
struct State{
 I price[Max]{},bound=0,used=0,dur=0;
 bitset<Max> seen;
 vector<int> rem;
 void begin(const Rent&f){
    bound=f.root;copy_n(f.initial,n,price);rem.resize(n);iota(rem.begin(),rem.end(),0);
 }
 I delta(const Rent&f,int i){
    // No incoming flow remains at an eligible task.
    assert(price[i]==f.peak[i]);
    I cost=0;
    for(int j:rem)cost+=max(0LL,f.d[i]*price[j]-f.d[j]*price[i]);
    for(auto [j,a]:f.out[i])if(a){
       for(int k:rem)if(k!=i&&k!=j){
          I gap=f.d[j]*price[k]-f.d[k]*price[j];
          if(gap>0)cost+=min(gap,f.d[k]*a);
       }
       price[j]+=a;
    }
    for(auto [j,a]:f.out[i])price[j]-=a;
    return cost;
 }
 void take(const Rent&f,int i,I extra){
    for(auto [j,a]:f.out[i])price[j]+=a;
    bound+=extra;used+=dur*job[i].fee;dur+=job[i].tok;
    seen.set(i);auto p=find(rem.begin(),rem.end(),i);*p=rem.back();rem.pop_back();
 }
};
}
