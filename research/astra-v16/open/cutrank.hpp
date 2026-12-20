// Integer line labelling induced by physical arcs, plus complete bounded-inversion DP.
#pragma once
#include <bits/stdc++.h>
namespace linecut {
using namespace std;
using i64=long long;
struct Dinic{
 struct Link{int y;int next;i64 c;};
 vector<Link> arc;
 vector<int> head,lev,ptr,buf;
 Dinic(int sz):head(sz,-1),lev(sz),ptr(sz),buf(sz){}
 void add(int x,int y,i64 c){
    if(c<=0)return;
    arc.push_back({y,head[x],c});head[x]=int(arc.size())-1;
    arc.push_back({x,head[y],0});head[y]=int(arc.size())-1;
 }
 bool bfs(int s,int t){
    fill(lev.begin(),lev.end(),-1);lev[s]=0;buf[0]=s;
    for(int l=0,r=1;l<r;l++){
       int x=buf[l];
       for(int i=head[x];i!=-1;i=arc[i].next){
          auto&a=arc[i];if(a.c&&lev[a.y]<0)lev[a.y]=lev[x]+1,buf[r++]=a.y;
       }
    }
    return lev[t]>=0;
 }
 i64 send(int x,int t,i64 f){
    if(x==t)return f;
    for(int&i=ptr[x];i!=-1;i=arc[i].next){
       auto&a=arc[i];if(a.c&&lev[a.y]==lev[x]+1){
           i64 g=send(a.y,t,min(f,a.c));
           if(g){a.c-=g;arc[i^1].c+=g;return g;}
       }
    }
    return 0;
 }
 i64 flow(int s,int t){
    i64 total=0;
    while(bfs(s,t)){ptr=head;while(i64 f=send(s,t,1LL<<60))total+=f;}
    return total;
 }
};
struct Model{
 struct Contact{int x,y;i64 w;};
 int N,B;
 vector<i64> data;
 vector<Contact> link;
 vector<pair<int,int>> need;
 Model(int n,int b):N(n),B(b),data(n*b){}
 i64 cost(const vector<int>&q,const vector<i64>&price)const{
    i64 s=0;
    for(int i=0;i<N;i++)s+=data[i*B+q[i]]+price[q[i]];
    for(auto [x,y,w]:link)s+=w*max({0,q[x]-q[y],q[y]-q[x]-1});
    for(auto [x,y]:need)if(q[x]>q[y])return 1LL<<61;
    return s;
 }
 i64 solve(const vector<i64>&price,vector<int>&q)const{
    const int L=B-1,S=N*L,T=S+1;
    Dinic g(T+1);g.arc.reserve((link.size()*4+4*N+2*need.size())*L);
    i64 base=0;
    // Reachable node (x,k) is a positive threshold q_x>k.
    for(int x=0;x<N;x++){
       base+=data[x*B]+price[0];
       for(int k=0;k<L;k++){
          i64 d=data[x*B+k+1]-data[x*B+k]+price[k+1]-price[k];
          if(d>=0)g.add(x*L+k,T,d);else{g.add(S,x*L+k,-d);base+=d;}
          if(k)g.add(x*L+k,x*L+k-1,1LL<<56);
       }
    }
    for(auto [x,y,w]:link)for(int k=0;k<L;k++){
       g.add(x*L+k,y*L+k,w);
       if(k)g.add(y*L+k,x*L+k-1,w);
    }
    for(auto [x,y]:need)for(int k=0;k<L;k++)g.add(x*L+k,y*L+k,1LL<<56);
    i64 value=base+g.flow(S,T);
    q.assign(N,0);
    for(int x=0;x<N;x++)for(int k=0;k<L;k++)q[x]+=(g.lev[x*L+k]>=0);
    assert(value==cost(q,price));
    return value;
 }
};
// Costs, gain and interactions supplied by the caller.
template<int K,class Token,class Transition>
pair<double,vector<int>> rearrange(const vector<int>&v,Token token,Transition value){
 static_assert(K>=2&&K<=10);
 const int n=v.size(),W=(1<<K)*K;
 const double BAD=-1.e150;
 vector<unsigned short> pred(n*W);
 vector<double> now(W,BAD),next(W);
 vector<i64> prefix(n+1);
 for(int i=0;i<n;i++)prefix[i+1]=prefix[i]+token(v[i]);
 now[0]=0;
 for(int t=0;t<n;t++){
    fill(next.begin(),next.end(),BAD);
    for(int mask=0;mask<(1<<K);mask+=2){
       int base=t-__builtin_popcount(mask);
       if(base<0||base+(mask?32-__builtin_clz(mask):0)>n)continue;
       i64 sum=prefix[base];
       for(int bits=mask;bits;bits&=bits-1)sum+=token(v[base+__builtin_ctz(bits)]);
       for(int b=0;b<K&&base+b<n;b++)if(!(mask>>b&1)){
          int q=mask|(1<<b),d=__builtin_ctz(~q);
          int id=(q>>d)*K+K+b-d;
          int x=v[base+b];
          for(int z=0;z<2*K;z++){
             int j=mask*K+z;
             if(now[j]<=BAD*.5)continue;
             int y=t?v[base+z-K]:n;
             double w=now[j]+value(y,x,sum);
             if(w>next[id])next[id]=w,pred[t*W+id]=static_cast<unsigned short>(j);
          }
       }
    }
    now.swap(next);
 }
 int id=max_element(now.begin(),now.end())-now.begin();
 double score=now[id];
 vector<int> order(n);
 for(int t=n-1;t>=0;t--){
    int mask=(id/(2*K))*2,base=t+1-__builtin_popcount(mask);
    order[t]=v[base+id-mask*K-K];id=pred[t*W+id];
 }
 return {score,move(order)};
}
}
