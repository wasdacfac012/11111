#include "../common.hpp"
#include "profile.hpp"
#include "cross.hpp"
using namespace routing;
int width,donors;long long cells=0;
bool accepts(const Seq&p){
  int a=0,r=0,t=0,k=0;
  while(k<n){
    int i=p[k++];
    if(a==r){
       if(i<t||i>t+width)return false;
       a=t;r=i;t=i+1;
    }else if(i==t)t++;
    else if(i==a)a++;
    else{
       if(i<=t||i>t+width)return false;
       int j=i+1;
       while(k<n&&p[k]==j)k++,j++;
       if(j-i>donors)return false;
       for(int h=a;h<r;h++)if(k==n||p[k++]!=h)return false;
       if(k==n)return false;
       a=t;r=i;t=j;
       if(p[k]==a)++a;else if(p[k]==t)++t;else return false;k++;
    }
  }
  return true;
}
int main(){
 auto t=make_unique<carry::Join>();mt19937 rng(58012);
 int all=0,valid=0,fit=0,middle=0,cases=240;
 for(int run=0;run<cases;run++){
   n=3+run%6;edges=0;Q=n*50000;fixedBill=0;
   width=1+rng()%5;donors=1+rng()%4;
   Seq q(n);iota(q.begin(),q.end(),0);
   for(int i=0;i<n;i++){preds[i].reset();succs[i].reset();pre[i].clear();post[i].clear();}
   for(int i=0;i<n;i++){
      Lo[i]=run%4==0?0:rng()%(i+1);Hi[i]=run%4==0?n-1:i+rng()%(n-i);
      job[i]={int(rng()%50001),1+int(rng()%10000)};
      for(int j=0;j<i;j++)if(run%4!=0&&rng()%9==0)++edges,preds[i].set(j),succs[j].set(i),pre[i].push_back(j),post[j].push_back(i);
      for(int j=0;j<n;j++)arc[i][j]={int(rng()%100001),int(rng()%1001)};
      arc[n][i]=arc[i][n]={};
   }
   capB=eval(q).bill+1;invB=1./capB;
   assert(t->build(q,width,donors,1.,400));
   assert(t->run(n,400));t->finish();middle+=t->best>1e-8;
   auto s=eval(q);double H=Q+s.arcs.gain;
   double ans[2]{};Seq p=q;
   assert(t->F.profile(donors,400)&&t->B.profile(donors,400));
   double f[2][9][9];
   for(auto &q:f)for(auto&w:q)fill_n(w,9,-1.e100);
   auto note=[&](int dir,double z){
      int last=n;for(int y:p)f[dir][last][y]=max(f[dir][last][y],z),last=y;
      f[dir][last][n]=max(f[dir][last][n],z);
   };
   do{
      ++all;auto x=eval(p);if(x.bill==INF)continue;++valid;
      double score=x.arcs.gain-s.arcs.gain-H*((x.arcs.risk-s.arcs.risk)*2e-6+(x.bill-s.bill)*invB);
      if(accepts(p))note(0,score),ans[0]=max(ans[0],score),++fit;
      Seq r=p;reverse(r.begin(),r.end());for(int&x:r)x=n-1-x;
      if(accepts(r))note(1,score),ans[1]=max(ans[1],score),++fit;
   }while(next_permutation(p.begin(),p.end()));
   for(int dir=0;dir<2;dir++)for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j&&j!=(i+1)%(n+1)){
      ++cells;double h=dir?t->B.force[i][j]:t->F.force[i][j];
      assert(fabs(h-f[dir][i][j])<1.e-6);
   }
   assert(abs(ans[0]-t->F.score)<1e-6&&abs(ans[1]-t->B.score)<1e-6);
 }
 cout<<"cases orders valid accepted_orientations joined_positive forced_cells\n"<<cases<<' '<<all<<' '<<valid<<' '<<fit<<' '<<middle<<' '<<cells<<'\n';
}
