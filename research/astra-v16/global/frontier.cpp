#define PROJECT_CORE
#include "cold.cpp"
#include "activate.hpp"
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 double until=argc>1?min(4.00,atof(argv[1])):4.00;
 auto g=make_unique<Guide>();g->fit();
 Seq ans;double best=-1;
 for(double mu:{.25,.70,1.50,3.,12.,100.,10000.})for(double b:{.4,1.}){
   auto p=g->extract(mu,b);double now=activation::points(p);
   if(now>best){best=now;ans=move(p);}
 }
 g.reset();if(ans.empty())return 3;
 auto s=make_unique<activation::Project>();
 if(argc>2)s->g.seed(strtoul(argv[2],nullptr,10));
 auto p=s->solve(ans,until-.01);
 if(eval(p).bill>capB)return 4;
 for(int x:p)cout<<x+1<<" ";cout<<"\n";
 cerr<<setprecision(14)<<best<<" "<<activation::points(p)<<" "<<s->count<<" "<<s->states<<" "<<s->improved<<" "<<sec()<<"\n";
}
