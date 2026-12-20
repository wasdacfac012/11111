#define ASTRA_CUTS_NO_MAIN
#include "AstraCuts.cpp"
using namespace cuts;
using namespace routing;
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):180;mt19937 gen(187624153);
 long long tested=0,perms=0,cutC=0,cutP=0,repairN=0;
 for(int e=0;e<N;e++){
   n=2+gen()%5;int m=n+1;
   Match A(m);for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(i!=j)A.w[i][j]=gen()%10000000;
   A.solve();
   auto z=inspect(A);vector<Cut> cs;
   for(auto&s:z.cycles)cs.push_back({Cut::CYCLE,s,{},L(s.size()-1),0});
   // A path-style inequality over arbitrary selected sources is enough
   // here to validate the algebraic forced-edge break calculation. Its
   // validity for routes is separately tested in cuts_selftest.
   Seq is(m);iota(is.begin(),is.end(),0);shuffle(is.begin(),is.end(),gen);is.resize(1+gen()%min(4,m));
   Seq tg;for(int i:is)tg.push_back(A.mate[i]);
   cs.push_back({Cut::PATH,is,tg,L(is.size()-1),0});
   for(auto x:cs){
      x.lambda=step(A,x);
      L exactDelta=minBreak(A,x),brute=inf;Seq a(m);iota(a.begin(),a.end(),0);
      do{
        perms++;L val=0;bool ok=true;
        for(int i=0;i<m;i++){if(A.w[i][a[i]]==-inf){ok=false;break;}val+=A.w[i][a[i]];}
        if(!ok)continue;
        L count=0;
        if(x.type==Cut::PATH){for(int t=0;t<int(x.rows.size());t++)count+=a[x.rows[t]]==x.targets[t];}
        else{BS s;for(int i:x.rows)s[i]=1;for(int i:x.rows)count+=s[a[i]];}
        if(count<=x.rhs)brute=min(brute,A.score-val);
      }while(next_permutation(a.begin(),a.end()));
      if(brute!=exactDelta)throw runtime_error("minBreak differs from brute");
      tested++;cutC+=x.type==Cut::CYCLE;cutP+=x.type==Cut::PATH;
      if(brute>=inf)continue;
      L cc=0;Match C=A;int r=0,l=0;
      L lim=coord(C,x,cc,r,l,sec()+1.);
      repairN+=r;
      auto B=C;B.solve();
      if(B.score!=C.score)throw runtime_error("coordinate repair mismatch");
      L maxRemoved=x.type==Cut::CYCLE?min(x.rows.size(),size_t(m)-x.rows.size()):x.rows.size();
      L safely=brute/maxRemoved;
      if(safely>0&&(lim<=0||C.score+cc>A.score-safely))throw runtime_error("safe coordinate decrease not attained");
      if(C.score+cc>A.score+maxRemoved)throw runtime_error("coordinate increased too much");
   }
 }
 cout<<"cases="<<N<<" cuts="<<tested<<" cycle="<<cutC<<" path="<<cutP<<" brute_match_permutations="<<perms<<" repairs="<<repairN<<" errors=0\n";
}
