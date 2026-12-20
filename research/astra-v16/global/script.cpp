#include "reader.hpp"
#include "script.hpp"
#include "activate.hpp"
using namespace routing;
struct Run{
 scriptdp::Engine e;
 activation::Project g;
 int trials=0,inserted=0,wins=0;
 mt19937 rng{15076213};
 Seq optimize(Seq p,double until){
   double best=activation::points(p);g.collect(p,until);e.price(g.H);
   while(sec()<until-.01&&!g.choices.empty()){
      Seq s=p;vector<pair<double,int>> ids;
      double noise=trials?g.unif()*60000:0;
      for(int j=0;j<(int)g.choices.size();j++)ids.push_back({g.choices[j].merit+noise*g.unif(),j});
      int limit=min<int>(400,ids.size());
      partial_sort(ids.begin(),ids.begin()+limit,ids.end(),greater<>());
      int m=0,volume=0;
      for(int i=0;i<limit;i++){
         if((i&31)==0&&sec()>=until-.005)break;
         const auto&w=g.choices[ids[i].second].q;
         auto next=e.merge(s,w);
         if(next.size()==s.size())continue;
         int h=e.volume(next,11,600000);
         if(h==INT_MAX)continue;
         ++m;volume=h;s.swap(next);
      }
      ++trials;inserted+=m;
      if(!m){if(trials>3)break;continue;}
      auto q=e.solve(s,g.H*g.mu*invB,until);
      if(q.empty())break;
      auto a=activation::points(q);
      if(a>best+1e-10){
         p=q;best=a;++wins;g.collect(p,until);e.price(g.H);
      }
   }
   return p;
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto g=make_unique<Run>();double start=activation::points(p);if(start<0)return 4;
 auto q=g->optimize(p,sec()+atof(argv[2]));
 cerr<<setprecision(13)<<argv[1]<<" "<<g->trials<<" "<<g->e.period<<" "<<g->inserted<<" "<<g->e.states<<" "<<g->wins<<" "<<start<<" "<<activation::points(q)-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}
