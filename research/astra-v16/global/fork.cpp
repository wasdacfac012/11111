#include "reader.hpp"
#include "fork.hpp"
using namespace routing;
struct Run:forked::Solver{
 mt19937 gen{15076213};
 vector<Seq> parents;
 Seq move(Seq anchor,double limit){
    until=limit;reset(anchor);auto z=eval(anchor);maxsteps=40;
    while(sec()<limit-.003){
       ++rounds;
       int m=min(n,18+int(gen()%43)),l=gen()%(n+1-m);
       int u=gen()%(parents.size()+2);
       const Seq&other=u<2?p:parents[u-2];
       double beta=z.bill<capB*.9998?1:1+gen()%100;
       mu=beta;rate=beta*H*invB;
       setup(l,l+m,other);bestScalar=0;
       branch(0,0);
       if(p!=answer){anchor=answer;reset(anchor);z=eval(anchor);}
    }
    return answer;
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto g=make_unique<Run>();double start=g->points(eval(p));if(start<0)return 4;
 if(argc>=4){
   ifstream h(argv[3]);Seq q(n);
   while(h.good()){
     for(int&i:q){if(!(h>>i))break;--i;}
     if(!h||eval(q).bill>capB)break;
     if(q!=p&&find(g->parents.begin(),g->parents.end(),q)==g->parents.end())g->parents.push_back(q);
   }
   sort(g->parents.begin(),g->parents.end(),[&](auto&a,auto&b){return g->points(eval(a))>g->points(eval(b));});
   if(g->parents.size()>5)g->parents.resize(5);
 }
 auto q=g->move(p,sec()+atof(argv[2]));
 cerr<<setprecision(13)<<argv[1]<<" "<<g->rounds<<" "<<g->nodes<<" "<<g->consistent<<" "<<g->DPs<<" "<<g->improved<<" "<<start<<" "<<g->points(eval(q))-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}
