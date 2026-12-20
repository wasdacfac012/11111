#include "reader.hpp"
#include "jumps.hpp"
#include "activate.hpp"
using namespace routing;
using interlock::Bits;
template<class Base> struct Driver:Base{
 using Base::until; using Base::init; using Base::build_jumps; using Base::optimize;
 mt19937 g{15076213};
 int attempts=0,complete=0,updates=0;
 vector<Seq> parents;
 vector<vector<Bits>> bands;
 activation::Project gen;
 Seq order;
 void refresh(const Seq&p){
    gen.collect(p,until);order.resize(gen.choices.size());iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](int a,int b){return gen.choices[a].merit>gen.choices[b].merit;});
 }
 int fill(const Seq&p){
   bands.assign(n+1,{});int nodes=0;
   auto append=[&](const Seq&v){
      Bits q;
      for(int j=1;j<=n;j++){
        q.set(v[j-1]);auto&r=bands[j];
        if(find(r.begin(),r.end(),q)==r.end())r.push_back(q),nodes++;
      }
   };
   append(p);
   shuffle(parents.begin(),parents.end(),g);
   for(auto&v:parents){
      if(nodes>=n*2)break;append(v);
   }
   int h=attempts;
   vector<int> chosen=order;
   if(h>0){
      vector<pair<double,int>> a;
      for(int i:order)a.emplace_back(-gen.choices[i].merit-(g()%85000),i);
      sort(a.begin(),a.end());for(int i=0;i<int(a.size());i++)chosen[i]=a[i].second;
   }
   for(int i:chosen){
      if(nodes>=4*n)break;append(gen.choices[i].q);
   }
   return nodes;
 }
 Seq run(Seq p,double limit){
   until=limit;double score=activation::points(p);refresh(p);
   while(sec()<until-.01){
      init(p,eval(p).bill>capB*.9998?1+g()%100:1.);
      int nlabels=fill(p);attempts++;
      if(!build_jumps(bands,5))continue;
      auto q=optimize();if(q.empty())break;
      complete++;double z=activation::points(q);
      if(z>score+1.e-10){score=z;p=q;updates++;refresh(p);}
   }
   return p;
 }
};
#ifndef CASCADE_CORE
using JumpRun=Driver<jumps::Chart>;
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);for(int&i:p){if(!(f>>i))return 3;--i;}
 auto s=make_unique<JumpRun>();
 if(argc>3){
   ifstream g(argv[3]);Seq q(n);
   while(g){
      for(int&x:q){if(!(g>>x))break;--x;}
      if(!g||activation::points(q)<0)break;
      if(find(s->parents.begin(),s->parents.end(),q)==s->parents.end())s->parents.push_back(q);
   }
   s->parents.push_back(p);for(auto&q:s->parents)if(activation::points(q)>activation::points(p))p=q;
 }
 double start=activation::points(p);if(start<0)return 4;
 auto q=s->run(p,sec()+atof(argv[2]));
 cerr<<setprecision(12)<<argv[1]<<" "<<s->attempts<<" "<<s->complete<<" "<<s->mats<<" "<<s->labels<<" "<<s->updates<<" "<<start<<" "<<activation::points(q)-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}

#endif
