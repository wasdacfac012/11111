#include "../common.hpp"
#include "carry.hpp"
using namespace routing;
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 Seq q(n);ifstream a(argv[1]);for(int&x:q){if(!(a>>x))return 3;--x;}
 auto t=make_unique<carry::Model>();double b=carry::val(eval(q));
 int width=argc>2?stoi(argv[2]):5,donors=argc>3?stoi(argv[3]):3;
 cerr<<setprecision(13)<<b<<' '<<eval(q).bill*invB<<' ';
 int steps=0;
 for(bool back:{false,true}){
    t->prepare(q,back,width,1.);
    Seq r=t->solve(donors,2.5);if(r.empty())break;
    auto s=eval(r),u=eval(q);assert(s.bill<INF);
    double direct=(s.arcs.gain-u.arcs.gain)-max(1,Q+u.arcs.gain)*(2.e-6*(s.arcs.risk-u.arcs.risk)+invB*(s.bill-u.bill));
    assert(fabs(t->score-direct)<1.e-4);
    if(carry::val(s)>b){q=r;b=carry::val(s);cerr<<back<<':'<<t->jumps<<' ';}
 }
 cerr<<b<<' '<<t->live<<' '<<t->tested<<' '<<t->taken<<' '<<sec()<<"\n";for(int x:q)cout<<x+1<<" ";cout<<"\n";
}
