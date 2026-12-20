#include "reader.hpp"
#include "activate.hpp"
using namespace routing;
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish())return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto v=activation::points(p);if(v<0)return 4;
 auto g=make_unique<activation::Project>();
 auto q=g->solve(p,sec()+atof(argv[2]));
 cerr<<setprecision(14)<<argv[1]<<" "<<g->choices.size()<<" "<<g->count<<" "<<g->solved<<" "<<g->states<<" "<<g->improved<<" "<<v<<" "<<activation::points(q)-v<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}
