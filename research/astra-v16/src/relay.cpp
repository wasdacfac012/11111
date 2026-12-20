#include "io.hpp"
#include "relay.hpp"
int main(int argc,char**argv){
 using namespace routing;AstraTextReader f;if(!f.load())return 2;
 Seq p(n);ifstream in(argv[1]);for(auto&x:p){in>>x;--x;}if(eval(p).bill>capB)return 3;
 auto r=make_unique<relay16::Relay>();double z=r->val(eval(p));
 p=r->run(p,sec()+atof(argv[2]),15076213);
 for(int x:p)cout<<x+1<<" ";cout<<"\n";
 cerr<<setprecision(12)<<r->moves<<" "<<r->proposals<<" "<<r->changes<<" "<<r->depth<<" "<<(exp(r->base)-exp(z))*100/(Q+100000.*(n-1))<<" "<<sec()<<"\n";
}
