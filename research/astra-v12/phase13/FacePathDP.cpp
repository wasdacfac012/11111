// Exact layered path pricing for AP-reduced-cost matrices. Repetition is
// intentionally permitted. The output path is a relaxed witness, not a solution.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>
using I=long long;
constexpr I FORB=-(1LL<<60), INF=1LL<<60, LIMIT=40000000000000LL;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::ifstream f(argv[1],std::ios::binary);int32_t n=0;
 f.read(reinterpret_cast<char*>(&n),sizeof(n));if(!f||n<1||n>500)return 3;
 std::vector<I>A((n+1)*(n+1)),D(n*n),rho(n);
 f.read(reinterpret_cast<char*>(A.data()),A.size()*sizeof(I));
 f.read(reinterpret_cast<char*>(D.data()),D.size()*sizeof(I));
 f.read(reinterpret_cast<char*>(rho.data()),rho.size()*sizeof(I));
 if(!f)return 3;
 for(I v:A)if(v!=FORB&&(v<0||v>LIMIT))return 3;
 for(I v:D)if(v!=FORB&&(v<0||v>LIMIT))return 3;
 I sumrho=0;for(I v:rho){if(v<-LIMIT||v>LIMIT)return 3;sumrho+=v;}
 std::vector<std::vector<int>>slots(n);
 for(int t=0;t<n;++t)for(int j=0;j<n;++j)if(D[j*n+t]!=FORB)slots[t].push_back(j);
 std::vector<I>prev(n,INF),next(n,INF);
 std::vector<int>parent(n*n,-1);
 for(int j:slots[0])if(A[n*(n+1)+j]!=FORB)prev[j]=A[n*(n+1)+j]+D[j*n]+rho[j];
 for(int t=1;t<n;++t){
  std::fill(next.begin(),next.end(),INF);
  for(int i:slots[t-1])if(prev[i]!=INF){
   const I*row=A.data()+i*(n+1);
   for(int j:slots[t]){
    I w=row[j];if(w==FORB)continue;
    I z=prev[i]+w;
    if(z<next[j]){next[j]=z;parent[t*n+j]=i;}
   }
  }
  for(int j:slots[t])if(next[j]!=INF)next[j]+=D[j*n+t]+rho[j];
  prev.swap(next);
 }
 I best=INF;int last=-1;
 for(int i:slots[n-1])if(prev[i]!=INF&&A[i*(n+1)+n]!=FORB){
  I z=prev[i]+A[i*(n+1)+n];if(z<best){best=z;last=i;}
 }
 if(last<0){std::cout<<"infeasible\n";return 0;}
 std::vector<int>p(n);
 for(int t=n-1;t>=0;--t){p[t]=last;if(t)last=parent[t*n+last];}
 I raw=0,priced=-sumrho;last=n;
 for(int t=0;t<n;++t){int j=p[t];raw+=A[last*(n+1)+j]+D[j*n+t];priced+=rho[j];last=j;}
 raw+=A[last*(n+1)+n];priced+=raw;
 if(priced!=best-sumrho)return 4;
 std::cout<<priced<<" "<<raw<<"\n";
 for(int j:p)std::cout<<j<<" ";std::cout<<"\n";
}
