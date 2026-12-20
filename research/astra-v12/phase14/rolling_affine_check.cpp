// Independent quadratic witness audit of the exact batch dominance routine.
#include "rolling_affine.hpp"
using namespace std;using Z=__int128_t;using L=long long;
struct Lb{L x,c,r;int id;};
int main(){
 mt19937_64 rng(338127133);uint64_t cuts=0,labels=0,checks=0,extra=0;
 for(int t=0;t<2000;++t){
  L B=1+(rng()%1000000000000000LL),g0=rng()%30000000,g1=g0+rng()%30000000;
  int m=2+rng()%140;vector<Lb> a;
  for(int i=0;i<m;++i){L c=rng()%(B+1),r=rng()%500001,x=1+rng()%35000000;a.push_back({x,c,r,i});}
  auto b=a;uint64_t prior=cuts;rolling_affine::filter(b,B,g0,g1,[](){return false;},cuts);
  vector<char> keep(m);for(auto&l:b)keep[l.id]=true;
  auto ok=[&](Lb a,Lb b){
   if(a.c>b.c)return false;
   auto A=astra_pareto::exp_interval(a.c,a.r,B),D=astra_pareto::exp_interval(b.c,b.r,B);
   return Z(a.x+g0)*A.lo>=Z(b.x+g0)*D.hi&&Z(a.x+g1)*A.lo>=Z(b.x+g1)*D.hi;
  };
  for(auto&l:a)if(!keep[l.id]){
   bool hit=false,old=false;
   for(auto&d:b){++checks;if(ok(d,l))hit=true;if(d.c<=l.c&&d.x>=l.x&&Z(d.c)*500000+Z(d.r)*B<=Z(l.c)*500000+Z(l.r)*B)old=true;}
   if(!hit){cerr<<"unsafe prune "<<t<<" "<<l.id<<"\n";return 2;}
   if(!old)++extra;
  }
  for(auto&i:b)for(auto&j:b)if(i.id!=j.id&&ok(i,j)){cerr<<"missed affine "<<t<<"\n";return 3;}
  labels+=m;if(cuts-prior!=a.size()-b.size())return 4;
 }
 cout<<"PASS 2000 label sets "<<labels<<" input labels "<<cuts<<" exact affine removes "<<checks<<" retained-witness comparisons "<<extra<<" beyond ordinary Pareto\n";
}
