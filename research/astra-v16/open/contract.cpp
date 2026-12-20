#include "io.hpp"
#include "contract.hpp"
using namespace contract16;
double points(Sol a){
 if(a.bill>capB)return 0;
 return 100.*(Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.bill*invB-2e-6*a.arcs.risk);
}
int main(int argc,char**argv){
 AstraTextReader t;if(!t.load())return 1;
 Seq p(n);ifstream f(argv[1]);for(int&x:p)f>>x,--x;
 if(eval(p).bill>capB)return 2;
 Seq best=p;mt19937 rng(829346);
 int H=Q+eval(p).arcs.gain;
 auto w=[&](int a,int b){return arc[a][b].gain-2.e-6*H*arc[a][b].risk;};
 auto ok=[&](int a,int b){return a!=b&&!preds[a][b]&&Lo[a]+1<=Hi[b]&&Lo[b]<=Hi[a]+1&&(succs[a]&preds[b]).none();};
 vector<double> out(n,-1e10),in(n,-1e10),rank(n);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int x=p[i],y=p[j];if(j==i+1||!ok(x,y))continue;
   out[x]=max(out[x],w(x,y));in[y]=max(in[y],w(x,y));
 }
 Seq ranking(n-1);iota(ranking.begin(),ranking.end(),1);
 auto F=make_unique<Family>();
 for(int rep=0;rep<12;rep++){
   for(int i=1;i<n;i++){
      int x=p[i-1],y=p[i];
      double u=w(x,y);
      if(rep%3==1)u-=.5*(out[x]+in[y]);
      if(rep%3==2)u=0;
      rank[i]=u+(rep<2?0:(double(rng())/rng.max()-.5)*40000.);
   }
   sort(ranking.begin(),ranking.end(),[&](int x,int y){return rank[x]>rank[y];});
   double ts=sec();
   auto r=F->threshold(p,ranking,160000,1e50);
   if(r.empty()){cerr<<rep<<" incomplete\n";continue;}
   auto a=eval(r);
   if(points(a)>points(eval(best)))best=r;
   cerr<<rep<<' '<<F->m<<' '<<F->graph.size()<<' '<<F->graph[F->root].sets<<' '<<F->graph[F->root].labels<<' '<<setprecision(13)<<points(eval(p))<<' '<<points(a)<<' '<<points(a)-points(eval(p))<<' '<<sec()-ts<<'\n';
 }
 for(int x:best)cout<<x+1<<' ';cout<<'\n';
}
