#include "../common.hpp"
#include "relay.hpp"
using namespace routing;
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 Seq q(n);ifstream a(argv[1]);for(int&x:q){if(!(a>>x))return 3;--x;}
 auto t=make_unique<relay::Table>();double b=relay::value(eval(q));
 cerr<<setprecision(13)<<b<<' '<<eval(q).bill*invB<<' ';
 for(int it=0;it<3;++it){
    bool used=false;
    for(int w=1;w<=6;++w)for(bool back:{false,true}){
       for(double mu:{1.,8.}){
          if(mu>1&&eval(q).bill*invB<.995)continue;
          t->init(q,back,w,mu);t->solve();
          if(t->out.size()){
             q=t->out;used=true;
             cerr<<(back?'-':'+')<<w<<','<<t->plan.size()<<','<<(t->best-b)<<' ';
             b=t->best;
          }
       }
    }
    if(!used)break;
 }
 cerr<<b<<' '<<sec()<<"\n";for(int x:q)cout<<x+1<<" ";cout<<"\n";
}
