#include "reader.hpp"
#include "portable.hpp"
using namespace routing;
struct Run:portable::Solver {
 mt19937 g{15076213};
 int tries=0,done=0,wins=0;
 double points(const Seq&p){
   auto v=eval(p);if(v.bill>capB)return -1;
   return 100.*(Q+v.arcs.gain)/max(1,Q+100000*(n-1))*exp(-v.bill*invB-v.arcs.risk/500000.);
 }
 Seq improve(Seq p,double stop){
   until=stop;double high=points(p);
   while(sec()<until-.005){
      init(p,eval(p).bill>capB*.9998?3+g()%100:1.);
      int maxlen=5+g()%4;Seq cuts{0};
      while(cuts.back()<n){
         int i=cuts.back();int a=min(n,i+1+int(g()%max(1,maxlen/2))),b=min(n,i+maxlen);
         int cut=a;double value=1e90;
         for(int j=a;j<=b;j++){
            double z=(j==n?-1e50:w[p[j-1]][p[j]])+g()%65000;
            if(z<value)value=z,cut=j;
         }
         cuts.push_back(cut);
      }
      int m=cuts.size()-1;
      vector<pair<double,int>> rank;
      for(int a=0;a<m;a++){
         int i=cuts[a],j=cuts[a+1];
         double z=(i?w[p[i-1]][p[i]]:70000)+(j<n?w[p[j-1]][p[j]]:70000);
         rank.emplace_back(z+(g()%180000),a);
      }
      sort(rank.begin(),rank.end());Seq moves;
      for(int i=0;i<min(m,6+int(tries%2));i++)moves.push_back(rank[i].second);
      ++tries;if(!setup(p,cuts,moves))continue;
      auto q=solve();if(q.empty())break;done++;
      double v=points(q);if(v>high+1e-10){wins++;p=q;high=v;}
   }
   return p;
 }
};
#ifndef PORTABLE_TEST
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish())return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto q=make_unique<Run>();double start=q->points(p);if(start<0)return 4;
 auto v=q->improve(p,sec()+atof(argv[2]));
 cerr<<setprecision(12)<<argv[1]<<" "<<q->tries<<" "<<q->done<<" "<<q->mats<<" "<<q->labels<<" "<<q->wins<<" "<<start<<" "<<q->points(v)-start<<" "<<sec()<<"\n";
 for(int x:v)cout<<x+1<<" ";
}
#endif
