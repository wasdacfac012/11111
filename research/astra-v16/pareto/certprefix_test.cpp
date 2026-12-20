#include "certprefix.hpp"
using namespace certprefix;
int main(){
 mt19937 g(9488871);
 L total=0,legal=0,trans=0,improve=0,strictA=0,strictB=0;
 for(int tc=0;tc<350;tc++){
   n=2+tc%7;Q=0;capB=fixedBill=100000;I mass=0;
   topo.clear();Seq p;
   for(int i=0;i<=n;i++){
      pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();
      for(int j=0;j<=n;j++){
         int gain=(i==n||j==n||tc%13==0)?0:g()%100001,risk=(i==n||j==n)?0:g()%1001;
         arc[i][j]={gain,tc%5==0?gain/100:risk};
      }
   }
   for(int i=0;i<n;i++){
      p.push_back(i);topo.push_back(i);Q+=g()%100001;
      job[i]={int(g()%50001),int(g()%10000)+1};
      if(tc%4==0)job[i].tok=4*job[i].fee;
      capB+=mass*job[i].fee;mass+=job[i].tok;
      Lo[i]=tc%2?g()%(i+1):0;Hi[i]=tc%2?i+g()%(n-i):n-1;
      for(int j=0;j<i;j++)if(tc%3&&g()%5==0){
         pre[i].push_back(j);post[j].push_back(i);preds[i]|=preds[j];preds[i].set(j);
         Lo[i]=max(Lo[i],Lo[j]+1);
      }
      Lo[i]=max(Lo[i],int(preds[i].count()));
      for(int j=0;j<i;j++)if(preds[i].test(j))succs[j].set(i);
   }
   for(int i=n-1;i>=0;i--){
      for(int j:post[i])Hi[i]=min(Hi[i],Hi[j]-1);
      Hi[i]=min(Hi[i],n-1-int(succs[i].count()));
   }
   capB+=tc%5==2?1000000000000LL:0;
   auto d=make_unique<Certificate>();
   assert(d->make(Q+60000LL*(n-1),2+2*(tc%7)));
   Prefix root;root.begin(*d);
   do{
      ++total;auto sol=eval(p);if(sol.bill>capB)continue;
      ++legal;auto q=root;
      // Whole objective using exact fractional products. The lower bound is integer.
      W product=(W(sol.bill)*d->quality-W(sol.arcs.gain)*capB)*2*scale;
      L risk=sol.arcs.risk*(2*scale/500000);
      auto check=[&](L low){assert(W(low-risk)*capB*d->quality<=product);};
      check(q.price(*d));
      for(int t=0;t<n;t++){
         int x=p[t];I step=q.rent.delta(d->f,x);
         assert(q.rent.bound+step<=capB*unit);
         q.extend(*d,t,x,step);
         ++trans;strictA+=q.edge.extra>0;strictB+=q.slot.extra>0;
         improve+=q.edge.extra+q.slot.extra>0;check(q.price(*d));
      }
      assert(q.rent.bound==sol.bill*unit);assert(!q.slot.bound());
      // The remaining singleton AP is relaxed; the last actual terminal edge costs zero.
      assert(q.edge.bound()<=0&&d->edge.cost[q.last][n]==0);
   }while(next_permutation(p.begin(),p.end()));
 }
 cout<<"{\"cases\":350,\"permutations\":"<<total<<",\"legal\":"<<legal
 <<",\"transitions\":"<<trans<<",\"edge_strict\":"<<strictA<<",\"slot_strict\":"<<strictB<<",\"one_strict\":"<<improve<<"}\n";
}
