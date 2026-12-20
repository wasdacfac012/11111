#pragma once
#include "ap.hpp"
namespace routing::recover {
struct Dual {
 Rent f;
 Charges edge,slot;
 double per,lambda,H;
 void build(double h,double mu){
   H=h;lambda=mu;per=mu*1.e4/(unit*double(capB));
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      edge.cost[j][i]=f.usable(i,j)?
          1.e4*(arc[i][j].risk/500000.-arc[i][j].gain/h)+.5*per*f.edge[i][j]:Big;
      if(i<n&&j<n)slot.cost[j][i]=(Lo[j]<=i&&i<=Hi[j])?.5*per*f.slot[i][j]:Big;
   }
 }
};
struct Node{
 State s;
 Matching a,b;
 int last;
 double prefix=0;
 bool init(const Dual&d){
    s.begin(d.f);last=n;
    return s.bound<=unit*capB&&a.init(d.edge,n+1)&&b.init(d.slot,n);
 }
 double optimistic(const Dual&d)const{
    return prefix+a.value+b.value+s.bound*d.per-(d.lambda-1.)*10000;
 }
 struct Action{int i;I step;double increase,score;};
 vector<Action> scan(const Dual&d,int t){
    a.all(last);b.all(t);
    vector<Action> moves;
    int eligible=0;
    for(int i:s.rem)if(Lo[i]<=t&&Hi[i]>=t&&(preds[i]&~s.seen).none())eligible++;
    for(int i:s.rem)if(Lo[i]<=t&&Hi[i]>=t&&(preds[i]&~s.seen).none()){
        double r=a.loss(last,i),q=b.loss(t,i);
        if(r+q>Big/2)continue;
        I z=s.delta(d.f,i);
        assert(z>=d.f.edge[last][i]&&z>=d.f.slot[t][i]);
        if(s.bound+z>capB*unit)continue;
        double inc=r+q+z*d.per-d.slot.cost[i][t];
        inc-=.5*d.per*d.f.edge[last][i];
        assert(inc>-.0001);
        moves.push_back({i,z,inc,inc});
    }
    sort(moves.begin(),moves.end(),[](auto x,auto y){return x.score<y.score;});return moves;
 }
 void extend(const Dual&d,int t,Action act){
    int i=act.i;
    s.take(d.f,i,act.step);
    prefix+=1.e4*(arc[last][i].risk/500000.-arc[last][i].gain/d.H);
    a.erase(last,i);b.erase(t,i);last=i;
 }
};
}
