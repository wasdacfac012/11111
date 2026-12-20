#include "../src/portfolio_pair.hpp"
#include <iostream>
#include <random>
#include <cassert>
int main(){
 using namespace astra_portfolio;
 std::mt19937_64 gen(5194602477ULL);
 size_t probes=0,feasible=0,ce=0;
 auto stop=[](){return false;};
 for(int t=0;t<6000;++t){
   std::vector<Opt>a(1+gen()%32),b(1+gen()%34);
   LL B=50000+gen()%2000000,X=120000+gen()%1000000,sl=gen()%20000;
   for(auto*r:{&a,&b})for(auto&v:*r){
      v.dg=int(gen()%80001)-40000;v.dr=int(gen()%3201)-1600;
      v.dc=int(gen()%100001)-50000;
   }
   if(t%23==0){for(auto*r:{&a,&b})for(auto&v:*r){v.dg=0;v.dr=0;v.dc=0;}}
   if(t%47==0){X=80000;for(auto*r:{&a,&b})for(auto&v:*r){v.dg=-40000;}}
   for(bool f:{false,true}){
      auto x=join(a,b,X,sl,B,f,stop,false),y=join(a,b,X,sl,B,f,stop,true);
      assert(x.complete&&y.complete); assert((x.l<0)==(y.l<0));
      if(x.l>=0){assert(compare(X,x.d,y.d,B,stop)==0);++feasible;}
      ce+=y.comparisons;probes+=a.size()*b.size();
   }
 }
 std::cout<<"PASS 6000 seeded banks, 12000 joins, "<<feasible<<" feasible joins, "<<probes
          <<" Cartesian pairs, "<<ce<<" exact envelope comparisons\n";
}
