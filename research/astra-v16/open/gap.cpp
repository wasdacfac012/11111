#include "io.hpp"
#include "gap.hpp"
int main(int argc,char**argv) {
 using namespace routing;
 AstraTextReader inp;if(!inp.load()||!freeRun)return 1;
 Seq p(n);iota(p.begin(),p.end(),0);
 if(argc>1&&string(argv[1])!="-"){
   ifstream is(argv[1]);for(auto&i:p){if(!(is>>i))return 2;--i;}
 }else sort(p.begin(),p.end(),[](int a,int b){return flip(job[a],job[b])>0;});
 auto solver=make_unique<gap16::Gap>();
 auto x=eval(p);if(x.bill>capB)return 3;
 auto q=solver->improve(p,argc>2?atof(argv[2]):.6,argc>3?stoull(argv[3]):15076213);
 auto y=eval(q);
 auto pts=[&](Sol a){return 100.*(Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.bill*invB-a.arcs.risk/500000.);};
 for(int j:q)cout<<j+1<<' ';cout<<'\n';
 cerr<<setprecision(12)<<pts(x)<<' '<<pts(y)<<' '<<pts(y)-pts(x)<<' '<<solver->checks<<' '<<solver->states<<' '<<solver->changes<<' '<<solver->depth<<' '<<sec()<<'\n';
}
