#include "../common.hpp"
#include "plain.hpp"
using namespace routing;
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 Seq q(n);ifstream a(argv[1]);for(int&x:q){if(!(a>>x))return 3;--x;}
 auto t=make_unique<ring::Ring>();double b=ring::value(eval(q));
 double allowance=argc>2?stod(argv[2]):.85;
 cerr<<setprecision(13)<<b<<' '<<eval(q).bill*invB<<' ';
 int steps=0;
 for(int iter=0;iter<2;iter++){
    bool ok=false;
    for(int mode:{1,2,0}){
       double deadline=min(allowance,sec()+allowance*.25);
       t->run(q,7,8,mode,deadline);
       if(t->changed){
          q=t->out;ok=true;++steps;
          b=t->best;cerr<<mode<<':'<<t->use<<' ';
       }
       if(sec()>=allowance)break;
    }
    if(!ok||sec()>=allowance)break;
 }
 cerr<<b<<' '<<t->paths<<' '<<t->closed<<' '<<t->legal<<' '<<sec()<<"\n";for(int x:q)cout<<x+1<<" ";cout<<"\n";
}
