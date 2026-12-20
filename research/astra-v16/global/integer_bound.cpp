#include "reader.hpp"
#include "integer_bound.hpp"
using namespace routing;
using namespace certificate;
int main(int argc,char**argv){
 AstraTextReader in;if(argc<2||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&x:p){if(!(f>>x))return 3;--x;}
 auto a=eval(p);if(a.bill>capB)return 4;
 int H=max(1,Q+a.arcs.gain);auto s=make_unique<Run>();s->estimate();
 for(int mu:{1,4,16,64,256})for(bool j:{false,true}){
    if(mu!=1&&s->M*1.05<capB)continue;
    auto [u,v]=s->bound(H,mu,j);
    cout<<n<<" "<<H<<" "<<Q+100000*(n-1)<<" "<<s->M<<" "<<capB<<" "<<s->slot.answer<<" "<<s->links<<" "<<mu<<" "<<j<<" "<<digits(u)<<" "<<digits(v)<<" "<<sec()<<"\n";
 }
}
