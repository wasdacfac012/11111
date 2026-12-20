#include "certcut.hpp"
long long coupled=0,exactcut=0;
long long refined=0,sharp=0,dis=0;
using namespace certmatch;
long long visited=0,cases=0,arcs=0,bad=0,tight=0,improved=0,positive=0,feasibleStates=0;
int main(int argc,char **argv){
 int tests=argc>1?stoi(argv[1]):280;
 mt19937 rng(21672413);
 for(int rep=0;rep<tests;rep++){
   int n=1+rep%9,m=1<<n;
   auto q=make_unique<Table>();
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){
      L x=rep%5==1?0:rep%5==2?int(rng()%9)-5:rep%5==3?(i<j?100000000000LL:-100000000000LL):int(rng()%10000)-5000;
      if(rep%4==0&&rng()%3==0)x=inf;
      if(rep%11==0&&i==0)x=inf;
      q->cost[i][j]=x;
   }
   vector<L> exact(m*m,inf);exact[0]=0;
   for(int x=1;x<m;x++)for(int y=1;y<m;y++)if(__builtin_popcount(x)==__builtin_popcount(y)){
      int i=__builtin_ctz(x);
      for(int b=y;b;b&=b-1){
         int j=__builtin_ctz(b);L w=exact[(x^(1<<i))*m+(y^(1<<j))];
         if(w<inf&&q->cost[i][j]<inf)exact[x*m+y]=min(exact[x*m+y],w+q->cost[i][j]);
      }
   }
   bool ok=q->build(n,2*(1+rep%7),rep%3!=1);++cases;
   assert(ok==(exact.back()<inf));
   if(!ok){++bad;continue;}
   assert(q->root.bound()==2*exact.back()); Coupling tax;tax.build(*q);
   for(int x=0;x<m;x++)for(int y=0;y<m;y++)if(__builtin_popcount(x)==__builtin_popcount(y)){
      auto s=q->root;int a=(m-1)^x,b=(m-1)^y;
      while(a){
         int i=__builtin_ctz(a),j=__builtin_ctz(b);L w=q->query(s,i,j);
         q->erase(s,i,j);assert(w==s.bound());a&=a-1;b&=b-1;
      }
      ++visited;assert(s.extra>=0&&s.bound()<=2*exact[x*m+y]);
      L surcharge=tax.query(s),joint=tax.combine(s);assert(joint>=surcharge&&s.bound()+joint<=2*exact[x*m+y]);
      assert(s.bound()+surcharge<=2*exact[x*m+y]);
      if(exact[x*m+y]<inf){
         coupled+=joint>surcharge;exactcut+=s.bound()+joint==2*exact[x*m+y];refined+=surcharge>0;sharp+=s.bound()+surcharge==2*exact[x*m+y];
         tight+=s.bound()==2*exact[x*m+y];improved+=s.extra>0;
         positive+=s.price<2*exact[x*m+y];++feasibleStates;
      }
      for(int h=x;h;h&=h-1)for(int l=y;l;l&=l-1){
         int i=__builtin_ctz(h),j=__builtin_ctz(l);if(q->cost[i][j]>=inf)continue;
         L u=q->query(s,i,j);++arcs;
         L added=tax.query(s,i,j);
         assert(u+added<=2*exact[(x^(1<<i))*m+(y^(1<<j))]);
         dis+=s.bound()+surcharge>2*q->cost[i][j]+u+added;
         assert(s.bound()<=2*q->cost[i][j]+u);
         assert(u<=2*exact[(x^(1<<i))*m+(y^(1<<j))]);
      }
   }
 }
 cout<<"{\"cases\":"<<cases<<",\"infeasible\":"<<bad<<",\"states\":"<<visited<<",\"feasible_states\":"<<feasibleStates
     <<",\"tight\":"<<tight<<",\"improvable\":"<<positive<<",\"improved\":"<<improved<<",\"transitions\":"<<arcs<<",\"refined\":"<<refined<<",\"sharp\":"<<sharp<<",\"nonmonotone\":"<<dis<<",\"coupled_stronger\":"<<coupled<<",\"coupled_exact\":"<<exactcut<<"}\n";
}
