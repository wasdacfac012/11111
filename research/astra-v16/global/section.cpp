#include "reader.hpp"
#include "section.hpp"
using namespace routing;
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto s=make_unique<section::Search>();double start=s->value(eval(p));if(start<0)return 4;
 auto q=s->search(p,sec()+atof(argv[2]));
 cerr<<setprecision(13)<<argv[1]<<" "<<s->rounds<<" "<<s->active<<" "<<s->finished<<" "<<s->nodes<<" "<<s->updates<<" "<<start<<" "<<s->high-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}
