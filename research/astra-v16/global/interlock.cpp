#include "reader.hpp"
#include "interlock.hpp"
using namespace routing;
using interlock::Bits;
struct Run:interlock::Graph{
 mt19937 g{15076213};
 int attempts=0,complete=0,updates=0;
 double points(const Seq&p){auto v=eval(p);if(v.bill>capB)return -1;return 100.*(Q+v.arcs.gain)/max(1,Q+100000*(n-1))*exp(-v.bill*invB-v.arcs.risk/500000.);}
 vector<Seq> parents;
 vector<vector<Bits>> bands;
 vector<Bits> mobile;
 void plan(const Seq&p){
   mobile.clear();bands.clear();Bits used;
   int target=min(n/12,4+int(g()%2));
   for(int z=0;z<target*8&&int(mobile.size())<target;z++){
      int x=g()%n,y=min(n,x+1+int(g()%5));Bits q;
      for(int t=x;t<y;t++)q.set(p[t]);
      if((used&q).none()){mobile.push_back(q);used|=q;}
   }
   vector<Seq> pool;Seq base;
   vector<bool> seam(n+1);
   for(int x:p)if(!used[x])base.push_back(x);else seam[base.size()]=true;
   for(auto&parent:parents){
      Seq t;for(int x:parent)if(!used[x])t.push_back(x);
      if(t!=base)pool.push_back(move(t));
   }
   shuffle(pool.begin(),pool.end(),g);if(pool.size()>4)pool.resize(4);
   Bits mask;int size=base.size();
   for(int t=0;t<size;){
      int span=min(size-t,3+int(g()%4));for(int j=0;j<span;j++){mask.set(base[t++]);if(seam[t])break;}
      vector<Bits> choices{mask};
      auto add=[&](Bits q){
         if(find(choices.begin(),choices.end(),q)==choices.end())choices.push_back(q);
      };
      if(t<size){
         for(auto&o:pool){Bits q;for(int j=0;j<t;j++)q.set(o[j]);add(q);}
         for(int j=0;j<6;j++){
            int a=t-1-g()%min(3,t),b=t+g()%min(3,size-t);Bits q=mask;
            q.reset(base[a]);q.set(base[b]);add(q);
         }
      }
      bands.push_back(move(choices));
   }
 }
 Seq improve(Seq p,double stop){
    until=stop;double best=points(p);
    while(sec()<until-.005){
       init(p,eval(p).bill>capB*.9998?1+g()%100:1.);
       plan(p);attempts++;
       if(!build(bands,mobile))continue;
       auto q=optimize();if(q.empty())break;
       complete++;double z=points(q);
       if(z>best+1e-10){best=z;p=q;updates++;}
    }
    return p;
 }
};
#ifndef INTERLOCK_TEST
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto s=make_unique<Run>();
 if(argc>3){
   ifstream g(argv[3]);Seq q(n);
   while(g){
      for(int&x:q){if(!(g>>x))break;--x;}
      if(!g||s->points(q)<0)break;
      if(find(s->parents.begin(),s->parents.end(),q)==s->parents.end())s->parents.push_back(q);
   }
   s->parents.push_back(p);for(auto&q:s->parents)if(s->points(q)>s->points(p))p=q;
 }
 double start=s->points(p);auto q=s->improve(p,sec()+atof(argv[2]));
 cerr<<setprecision(12)<<argv[1]<<" "<<s->attempts<<" "<<s->complete<<" "<<s->mats<<" "<<s->labels<<" "<<s->updates<<" "<<start<<" "<<s->points(q)-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}
#endif
