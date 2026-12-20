#include "rank_transition_cut.hpp"
#include <iostream>
#include <random>
#include <cassert>
using namespace rankcuts;
using namespace std;
int main(){
 uint64_t certificates=0,setchecks=0,timechecks=0,segmentchecks=0,jointchecks=0;
 mt19937 gen(20261220);
 for(int n=1;n<=8;++n){
  vector<int> p(n),pos(n),mate(n+1); iota(p.begin(),p.end(),0);
  do{
   mate[n]=p[0]; for(int t=0;t<n;++t){pos[p[t]]=t;mate[p[t]]=t==n-1?n:p[t+1];}
   // Enumerate all S and lambda (exactly max over lambda for safety).
   auto x=permutationX(mate),y=permutationY(pos);
   for(int mask=0;mask<(1<<n);++mask){
    vector<unsigned char>s(n);for(int i=0;i<n;++i)s[i]=(mask>>i)&1;
    auto c=separateSet(x,y,s);if(c.rhs!=c.lhs)throw runtime_error("true variation equality failed");
    ++certificates;
   }
  }while(next_permutation(p.begin(),p.end()));
 }
 for(int sample=0;sample<300;++sample){
  int n=2+gen()%7,Q=1+gen()%4;
  Matrix x(n+1,vector<I>(n+1)),y(n,vector<I>(n)); vector<int>mate(n+1),pos(n);
  for(int k=0;k<Q;++k){
   iota(mate.begin(),mate.end(),0);shuffle(mate.begin(),mate.end(),gen);
   iota(pos.begin(),pos.end(),0);shuffle(pos.begin(),pos.end(),gen);
   for(int i=0;i<=n;++i)++x[i][mate[i]];for(int i=0;i<n;++i)++y[i][pos[i]];
  }
  // Both exact conditional separators vs all opposite-side configurations.
  for(int repeat=0;repeat<6;++repeat){
   vector<unsigned char>s(n),lambda(n);for(int i=0;i<n;++i){s[i]=gen()%2;lambda[i]=gen()%2;}
   I best=0;
   for(int mask=0;mask<(1<<n);++mask){
    vector<unsigned char>u(n);for(int i=0;i<n;++i)u[i]=(mask>>i)&1;
    best=max(best,evaluate(x,y,s,u).violation());
   }
   auto cs=separateSet(x,y,s); // best may be negative for non-empty fixed S.
   // lambda=0 gives -lhs, so initialize with minimum integer and redo when best=0.
   I actual=std::numeric_limits<I>::min();
   for(int mask=0;mask<(1<<n);++mask){vector<unsigned char>u(n);for(int i=0;i<n;++i)u[i]=(mask>>i)&1;actual=max(actual,evaluate(x,y,s,u).violation());}
   if(actual!=cs.violation())throw runtime_error("fixed S separator failed");++setchecks;
   best=0;
   for(int mask=0;mask<(1<<n);++mask){
    vector<unsigned char>u(n);for(int i=0;i<n;++i)u[i]=(mask>>i)&1;
    best=max(best,evaluate(x,y,u,lambda).violation());
   }
   if(separateTime(x,y,lambda).violation()!=best)throw runtime_error("fixed time separator failed");++timechecks;
  }
 }
 // Exhaustive integral pair coupling up to N=5 with every no-self arc AP and slot AP.
 for(int n=2;n<=5;++n){
  vector<int>m(n+1),pos(n),p(n);iota(m.begin(),m.end(),0);
  do{
   bool valid=true;for(int i=0;i<=n;++i)if(m[i]==i)valid=false;if(!valid)continue;
   iota(pos.begin(),pos.end(),0);
   do{
    auto x=permutationX(m),y=permutationY(pos);auto r=integralSegments(m,pos);
    auto c=separateSet(x,y,r.s);if(c.violation()!=r.strongest)throw runtime_error("segment reconstruction mismatch");++segmentchecks;
    // Independently enumerate all sets; anchor cuts disambiguate reversal.
    I strongest=0;for(int mask=0;mask<(1<<n);++mask){vector<unsigned char>s(n);for(int i=0;i<n;++i)s[i]=(mask>>i)&1;strongest=max(strongest,separateSet(x,y,s).violation());}
    for(int i=0;i<n;++i)p[pos[i]]=i;
    bool exact=m[n]==p[0];for(int t=0;t<n;++t)exact=exact&&m[p[t]]==(t+1==n?n:p[t+1]);
    if(exact!=(strongest==0&&!r.dummyStarts&&!r.dummyEnds))throw runtime_error("integral sufficiency failed");
    if(exact!=(r.strongest==0&&!r.dummyStarts&&!r.dummyEnds))throw runtime_error("segment sufficiency failed");++jointchecks;
   }while(next_permutation(pos.begin(),pos.end()));
  }while(next_permutation(m.begin(),m.end()));
 }
 cout<<"legal route/set equalities "<<certificates<<" fixed-S checks "<<setchecks<<" fixed-time mincut checks "<<timechecks<<" segment reconstruction "<<segmentchecks<<" integral sufficiency "<<jointchecks<<" all passed\n";
}
