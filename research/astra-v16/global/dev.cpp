#include "reader.hpp"
#include "ticket.hpp"
using namespace routing;
int main(int argc,char**argv){
  AstraTextReader r;if(!r.load()||!r.finish()||argc<2)return 2;
  ifstream f(argv[1]);Seq p(n);for(auto&i:p){if(!(f>>i))return 3;--i;}
  if(eval(p).bill>capB)return 4;
  ticket::Solver s(15076213,sec()+(argc>2?atof(argv[2]):.5));
  s.bidding=argc>4;auto q=s.run(p,argc>3);
  auto pt=[](const Seq&a){return 100.*exp(ticket::Solver::value(eval(a)))/max(1.,Q+100000.*(n-1));};
  cerr<<argv[1]<<" "<<s.count<<" "<<s.success<<setprecision(12)<<" "<<pt(p)<<" "<<pt(q)<<" "<<pt(q)-pt(p)<<" "<<sec()<<"\n";
  for(auto x:q)cout<<x+1<<" ";
}
