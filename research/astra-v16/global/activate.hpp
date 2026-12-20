#pragma once
#include "many.hpp"
namespace activation {
using namespace routing;
double points(const Seq&p){
  auto a=eval(p);if(a.bill>capB)return -1;
  return 100.*max(n==1?1:0,Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.bill*invB-a.arcs.risk/500000.);
}
struct Project{
  struct Move {int a,b;double merit;Seq q;};
  double weight[Max][Max];
  int index[Max];
  double H,mu;
  vector<Move> choices;
  int count=0,solved=0,improved=0;long long states=0;
  mt19937 g{15076213};
  double unif(){return (g()+.5)/4294967296.;}
  void collect(const Seq&p,double until){
    choices.clear();auto ev=eval(p);H=max(1,Q+ev.arcs.gain);
    mu=ev.bill>capB*.9999?6.:1.;
    for(int x=0;x<n;x++)for(int y=0;y<n;y++)weight[x][y]=arc[x][y].gain-H*arc[x][y].risk/500000.;
    for(int i=0;i<n;i++)index[p[i]]=i;
    vector<tuple<double,int,int>> opportunities;
    for(int i=0;i<n;i++){
      int x=p[i];
      for(int j=0;j<n;j++){
        int y=p[j];
        if(j==i||j==i+1||preds[x][y]||Lo[x]>=Hi[y]||Hi[x]+1<Lo[y]||(succs[x]&preds[y]).any())continue;
        double v=weight[x][y]-.5*((i+1<n?weight[x][p[i+1]]:0)+(j?weight[p[j-1]][y]:0));
        if(v<-12000.)continue;
        opportunities.emplace_back(v,i,j);
      }
    }
    int take=min<int>(opportunities.size(),14*n);
    partial_sort(opportunities.begin(),opportunities.begin()+take,opportunities.end(),greater<>());
    vector<I64> sum(n+1),cost(n+1);
    for(int i=0;i<n;i++){
      sum[i+1]=sum[i]+job[p[i]].tok;
      cost[i+1]=cost[i]+sum[i]*job[p[i]].fee;
    }
    for(int h=0;h<take;h++){
      if((h&63)==0&&sec()>=until)return;
      auto [premium,i,j]=opportunities[h];int x=p[i],y=p[j],a=min(i,j),b=max(i,j);
      int target=clamp((i+j)/2,max(Lo[x],Lo[y]-1),min(Hi[x],Hi[y]-1));
      Move best{x,y,-1.e100,{}};
      int left[Max],right[Max];
      for(int split:{a,b,target}){
        int nl=0,nr=0;
        for(int t=a+1;t<b;t++){
          int z=p[t];
          if(preds[x][z]||preds[y][z])left[nl++]=z;
          else if(succs[x][z]||succs[y][z])right[nr++]=z;
          else if(t<split)left[nl++]=z;else right[nr++]=z;
        }
        if(a+nl<Lo[x]||a+nl>Hi[x]||a+nl+1<Lo[y]||a+nl+1>Hi[y])continue;
        left[nl++]=x;left[nl++]=y;copy_n(right,nr,left+nl);nl+=nr;
        I64 tok=sum[a],bill=0;bool ok=true;int edits=0,last=a?p[a-1]:n;
        double extra=0;
        for(int t=a;t<=b;t++){
          int z=left[t-a];if(t<Lo[z]||t>Hi[z]){ok=false;break;}
          if(last!=n&&index[last]+1!=index[z])edits++;
          extra+=weight[last][z]-weight[t?p[t-1]:n][p[t]];
          bill+=tok*job[z].fee;tok+=job[z].tok;last=z;
        }
        if(!ok)continue;
        int next=b+1<n?p[b+1]:n;
        extra+=weight[last][next]-weight[p[b]][next];
        if(next!=n&&index[last]+1!=index[next])edits++;
        I64 diff=bill-(cost[b+1]-cost[a]);
        double merit=premium-.35*max(0.,diff*H*mu*invB)+.25*extra/max(1,edits)-2800*edits;
        if(merit>best.merit){
          best.merit=merit;best.q=p;copy_n(left,nl,best.q.begin()+a);
        }
      }
      if(!best.q.empty())choices.push_back(move(best));
    }
  }
  Seq solve(Seq p,double until,int limit=200000){
    auto d=make_unique<many::Multi>();d->deadline=until;
    collect(p,until);double best=points(p);
    while(sec()<until-.005&&!choices.empty()){
      vector<pair<double,int>> v;double noise=count?30000.*unif():0;
      for(int i=0;i<int(choices.size());i++)v.emplace_back(choices[i].merit+noise*unif(),i);
      int r=min<int>(v.size(),192);
      partial_sort(v.begin(),v.begin()+r,v.end(),greater<>());
      vector<Seq> pool{p};for(int i=0;i<r;i++)pool.push_back(choices[v[i].second].q);
      int hi=pool.size(),lo=1;
      while(hi>lo&&sec()<until-.003){
        int mid=(hi+lo+1)/2;
        if(d->build(pool,mid,n,limit,true))lo=mid;else hi=mid-1;
      }
      count++;
      if(lo<2||!d->build(pool,lo,n,limit,true)){
        if(count>8)break;
        continue;
      }
      solved++;states+=d->volume;
      auto q=d->solve(H*mu);
      if(q.empty())break;
      auto val=points(q);
      if(val>best+1.e-10){
        best=val;p=q;improved++;collect(p,until);
      }
    }
    return p;
  }
};
}
