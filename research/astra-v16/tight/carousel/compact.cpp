#include "../common.hpp"
#include "compact.hpp"
#include "cross.hpp"
using namespace routing;
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 Seq q(n);ifstream a(argv[1]);for(int&x:q){if(!(a>>x))return 3;--x;}
 auto t=make_unique<carry::Join>();double b=carry::val(eval(q));
 int width=argc>2?stoi(argv[2]):4,donors=argc>3?stoi(argv[3]):3;
 cerr<<setprecision(13)<<b<<' '<<eval(q).bill*invB<<' ';
 if(t->build(q,width,donors,1.,2.5)){
   auto s=sec();bool all=t->run(20,min(2.5,s+.7));t->finish();
   if(t->bestval>b){q=t->out;b=t->bestval;cerr<<all<<':'<<t->best<<' ';}
 }
 cerr<<b<<' '<<t->F.live+t->B.live<<' '<<t->count<<' '<<t->ok<<' '<<sec()<<"\n";for(int x:q)cout<<x+1<<" ";cout<<"\n";
}
