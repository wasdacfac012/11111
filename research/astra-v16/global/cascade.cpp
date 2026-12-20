#define PROJECT_CORE
#define CASCADE_CORE
#include "cold.cpp"
#include "cascade.hpp"
#include "jumps.cpp"
using namespace routing;
struct Solve:Driver<cascade::Chart>{
 Seq solve(Seq p,double deadline){
    until=deadline;double high=activation::points(p);refresh(p);
    while(sec()<until-.012){
       init(p,eval(p).bill>capB*.9998?1+g()%100:1.);
       fill(p);attempts++;
       if(!build_jumps(bands,5)){
          if(attempts>1000)break;
          continue;
       }
       auto q=fold();if(q.empty())break;
       complete++;double z=activation::points(q);
       if(z>high+1.e-10){
          high=z;updates++;p=q;
          refresh(p);
       }
    }
    return p;
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 auto a=make_unique<Guide>();a->fit();
 Seq p;double high=-1;
 for(double mu:{.25,.70,1.50,3.,12.,100.,10000.})for(double h:{.4,1.}){
    Seq q=a->extract(mu,h);double v=activation::points(q);
    if(v>high)high=v,p=q;
 }
 if(p.empty())return 3;
 a.reset();auto s=make_unique<Solve>();
 double until=argc>1?min(3.93,atof(argv[1])):3.80;
 auto q=n>=2?s->solve(p,until):p;
 if(eval(q).bill>capB)return 4;
 for(int x:q)cout<<x+1<<" ";
 cout<<"\n";
 cerr<<setprecision(14)<<high<<" "<<activation::points(q)<<" "<<s->complete<<" "<<s->labels<<" "<<s->updates<<" "<<sec()<<" "<<s->mats<<"\n";
}
