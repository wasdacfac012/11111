// V14, exact layered shortest path with rank-local task visit constraints.
// Independent C++17 research oracle; its path is NOT a contest solution.
// Binary input: n:int32, nonnegative int64 A[(n+1)^2], D[n*n], FORB=-2^60.
// Constraints in optional text file: task l r exact(0/1), 0-based, inclusive.
// Any distinct route satisfies at-most-once intervals; exact-one interval is
// safe only if every allowed rank of the task is within it (checked).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
using I=long long;
constexpr I FORB=-(1LL<<60),INF=1LL<<60,LIMIT=40000000000000LL;
struct Cut{int i,l,r,exact;bool operator==(Cut const&b)const{return std::tie(i,l,r,exact)==std::tie(b.i,b.l,b.r,b.exact);}};
struct Path{I value=INF;std::vector<int>p;long long arcs=0,accepted=0,states=0,loops=0;double sec=0;};
struct Solver{
 int n,K,M; I base=INF;
 std::vector<I>A,D,F,H;std::vector<std::vector<int>>slots;
 Solver(std::string file,int width):K(width),M(0){
  std::ifstream f(file,std::ios::binary);int32_t m=0;f.read((char*)&m,4);n=m;
  if(!f || n<1 || n>500 || K<0 || K>7)throw std::runtime_error("size");
  M=1<<K;
  A.resize((n+1)*(n+1));D.resize(n*n);f.read((char*)A.data(),A.size()*8);f.read((char*)D.data(),D.size()*8);
  if(!f)throw std::runtime_error("read");
  for(I a:A)if(a!=FORB&&(a<0||a>LIMIT))throw std::runtime_error("A range");
  for(I a:D)if(a!=FORB&&(a<0||a>LIMIT))throw std::runtime_error("D range");
  slots.resize(n);for(int t=0;t<n;++t)for(int i=0;i<n;++i)if(d(i,t)!=FORB)slots[t].push_back(i);
  F.assign(n*n,INF);H.assign(n*n,INF);
  for(int j:slots[0])if(a(n,j)!=FORB)F[j]=a(n,j)+d(j,0);
  for(int t=1;t<n;++t){
   auto*ff=F.data()+t*n;auto*fp=ff-n;
   for(int i:slots[t-1])if(fp[i]!=INF)for(int j:slots[t])if(a(i,j)!=FORB)
    ff[j]=std::min(ff[j],fp[i]+a(i,j));
   for(int j:slots[t])if(ff[j]!=INF)ff[j]+=d(j,t);
  }
  for(int i:slots[n-1])if(a(i,n)!=FORB){H[(n-1)*n+i]=a(i,n);if(F[(n-1)*n+i]!=INF)base=std::min(base,F[(n-1)*n+i]+a(i,n));}
  for(int t=n-2;t>=0;--t){
   auto*hh=H.data()+t*n;auto*hn=hh+n;
   for(int i:slots[t])for(int j:slots[t+1])if(hn[j]!=INF&&a(i,j)!=FORB)
    hh[i]=std::min(hh[i],a(i,j)+d(j,t+1)+hn[j]);
  }
 }
 I a(int i,int j)const{return A[i*(n+1)+j];}
 I d(int i,int t)const{return D[i*n+t];}
 bool validate(Cut c)const{
  if(c.i<0||c.i>=n||c.l<0||c.l>c.r||c.r>=n||c.exact<0||c.exact>1)return false;
  if(c.exact)for(int t=0;t<n;++t)if(d(c.i,t)!=FORB&&(t<c.l||t>c.r))return false;
  return true;
 }
 // Interval coloring (inclusive endpoints) uses <=K colors iff overlap<=K.
 // At rank t, "active" denotes memory just AFTER all ending cuts are retired.
 bool masks(std::vector<Cut>cuts,std::vector<int>&bits,std::vector<int>&end,std::vector<int>&due,std::vector<int>&active)const{
  bits.assign(n*n,0);end.assign(n,0);due.assign(n,0);active.assign(n,0);
  std::sort(cuts.begin(),cuts.end(),[](Cut a,Cut b){return std::tie(a.l,a.r,a.i,a.exact)<std::tie(b.l,b.r,b.i,b.exact);});
  std::vector<int>until(K,-1);
  for(auto c:cuts){
   if(!validate(c))throw std::runtime_error("invalid cut");
   int k=0;while(k<K&&until[k]>=c.l)++k;if(k==K)return false;
   until[k]=c.r;int bit=1<<k;
   for(int t=c.l;t<=c.r;++t){bits[t*n+c.i]|=bit;if(t<c.r)active[t]|=bit;}
   end[c.r]|=bit;if(c.exact)due[c.r]|=bit;
  }
  return true;
 }
 Path run(const std::vector<Cut>&cuts,I B)const{
  auto st=std::chrono::steady_clock::now();Path result;
  std::vector<int>bits,end,due,active;
  if(!masks(cuts,bits,end,due,active))throw std::runtime_error("width overflow");
  if(B<0||B>=INF/8)throw std::runtime_error("B range");
  // All true costs <=B use only vertices/edges surviving F+H.
  // All rejected paths have integer cost >= B+1. Return min if present,
  // otherwise B+1 as a safe clipped lower bound, not a false infeasibility proof.
  std::vector<I>prev(n*M,INF),next(n*M,INF);
  std::vector<int>parent((size_t)n*n*M,-1),map(n*M,-1),sub,live;
  auto cap=[&](int t,int j)->I{return H[t*n+j]==INF?-1:B-H[t*n+j];};
  auto trans=[&](int t,int j,int m)->int{
   int v=bits[t*n+j];if(m&v)return -1;
   m|=v;if((m&due[t])!=due[t])return -1;return m&~end[t];
  };
  for(int j:slots[0])if(a(n,j)!=FORB && a(n,j)+d(j,0)<=cap(0,j)){
    int m=trans(0,j,0);if(m>=0)prev[j*M+m]=a(n,j)+d(j,0);
  }
  for(int t=1;t<n;++t){
   std::fill(next.begin(),next.end(),INF);sub.clear();
   for(int m=0;m<M;++m)if((m&~active[t-1])==0)sub.push_back(m);
   for(int j:slots[t])for(int m:sub)map[j*M+m]=trans(t,j,m);
   auto pp=parent.data()+(size_t)t*n*M;
   for(int i:slots[t-1]){
    auto src=prev.data()+i*M;live.clear();I mn=INF;
    for(int m:sub)if(src[m]!=INF){live.push_back(m);mn=std::min(mn,src[m]);}
    result.states+=live.size();if(live.empty())continue;
    const I*row=A.data()+i*(n+1);
    for(int j:slots[t]){
     ++result.arcs;
     if(row[j]==FORB||H[t*n+j]==INF)continue;
     I w=row[j]+d(j,t),cutoff=cap(t,j)-w;
     if(mn>cutoff)continue;
     ++result.accepted;result.loops+=live.size();
     auto dst=next.data()+j*M;auto tp=pp+j*M;auto mp=map.data()+j*M;
     for(int m:live){int k=mp[m];if(k<0||src[m]>cutoff)continue;
      I val=src[m]+w;if(val<dst[k]){dst[k]=val;tp[k]=i*M+m;}
     }
    }
   }
   prev.swap(next);
  }
  I best=B+1;int node=-1;
  for(int i:slots[n-1])if(a(i,n)!=FORB&&prev[i*M]!=INF){
   I v=prev[i*M]+a(i,n);if(v<best){best=v;node=i*M;}
  }
  result.value=best;
  if(node>=0){
   result.p.resize(n);
   for(int t=n-1;t>=0;--t){if(node<0)throw std::runtime_error("parent");result.p[t]=node/M;if(t)node=parent[(size_t)t*n*M+node];}
   I val=0;int i=n;for(int t=0;t<n;i=result.p[t++])val+=a(i,result.p[t])+d(result.p[t],t);val+=a(i,n);
   if(val!=best)throw std::runtime_error("trace value");
   for(auto c:cuts){int q=std::count(result.p.begin()+c.l,result.p.begin()+c.r+1,c.i);if(q>1||(c.exact&&q!=1))throw std::runtime_error("trace cut");}
  }
  result.sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-st).count();return result;
 }
 // Select all disjointly colorable violated intervals, shortest-distance first.
 // A cut's endpoints are consecutive occurrences in the currently cheapest path.
 // Optional exact-quota cuts have higher priority for omitted/repeated task.
 int refine(std::vector<Cut>&cuts,const std::vector<int>&p,int mode,int per_round)const{
  std::vector<int>cnt(n),last(n,-1),occ(n),lo(n,n),hi(n,-1);std::vector<Cut>possible;
  for(int t=0;t<n;++t){int i=p[t];++cnt[i];if(last[i]>=0)possible.push_back({i,last[i],t,0});last[i]=t;}
  if(mode==1||mode==2){
   possible.clear();
   for(int i=0;i<n;++i)if(cnt[i]!=1){for(int t=0;t<n;++t)if(d(i,t)!=FORB){lo[i]=std::min(lo[i],t);hi[i]=std::max(hi[i],t);}
    if(hi[i]>=0)possible.push_back({i,lo[i],hi[i],1});}
  }
  if(mode==0||mode==3)std::sort(possible.begin(),possible.end(),[&](Cut a,Cut b){
   if(a.r-a.l!=b.r-b.l)return a.r-a.l<b.r-b.l;
   if(cnt[a.i]!=cnt[b.i])return cnt[a.i]>cnt[b.i];return std::tie(a.i,a.l)<std::tie(b.i,b.l);
  });
  else if(mode==1)std::sort(possible.begin(),possible.end(),[&](Cut a,Cut b){if(cnt[a.i]!=cnt[b.i])return cnt[a.i]>cnt[b.i];return std::tie(a.i,a.l)<std::tie(b.i,b.l);});
  else std::sort(possible.begin(),possible.end(),[&](Cut a,Cut b){
   // Missing-task priority measured by its unrestricted minimum F+H.
   auto key=[&](Cut c){I v=INF;for(int t=c.l;t<=c.r;++t)if(F[t*n+c.i]!=INF&&H[t*n+c.i]!=INF)v=std::min(v,F[t*n+c.i]+H[t*n+c.i]);return v;};
   I x=key(a),y=key(b);return x==y?a.i<b.i:x>y;
  });
  for(auto c:cuts)for(int t=c.l;t<=c.r;++t)++occ[t];
  int add=0;for(auto c:possible){
   if(add>=per_round)break;
   if(std::find(cuts.begin(),cuts.end(),c)!=cuts.end())continue;
   bool ok=true;for(int t=c.l;t<=c.r;++t)if(occ[t]>=K){ok=false;break;}
   if(ok){cuts.push_back(c);for(int t=c.l;t<=c.r;++t)++occ[t];++add;}
  }
  return add;
 }
};
int main(int argc,char**argv){
 // input width upper-threshold rounds mode cuts-per-round [initial-cuts]
 if(argc<7||argc>8){std::cerr<<"usage: file width B rounds mode max_add [cutfile]\n";return 2;}
 try{
  Solver s(argv[1],std::stoi(argv[2]));I B=std::stoll(argv[3]);int rounds=std::stoi(argv[4]),mode=std::stoi(argv[5]),add=std::stoi(argv[6]);
  std::vector<Cut>cuts;if(argc==8){std::ifstream f(argv[7]);Cut c;while(f>>c.i>>c.l>>c.r>>c.exact)cuts.push_back(c);if(!f.eof())throw std::runtime_error("cutfile");}
  std::cout<<"base "<<s.base<<"\n";
  if(B<0)B=(I)std::min<__int128>(INF/8-1,std::max<__int128>(1000,(__int128)s.base*(-(__int128)B)));
  I previous=0;
  for(int r=0;r<rounds;++r){
   Path p=s.run(cuts,B);if(p.value<previous)throw std::runtime_error("monotonic");previous=p.value;
   std::vector<int>u=p.p;std::sort(u.begin(),u.end());int unique=std::unique(u.begin(),u.end())-u.begin();
   std::cout<<"round "<<r<<" "<<cuts.size()<<" "<<B<<" "<<p.value<<" "<<unique<<" "<<p.sec<<" "<<p.arcs<<" "<<p.accepted<<" "<<p.states<<" "<<p.loops<<"\n";
   if(!p.p.empty()){std::cout<<"path";for(int i:p.p)std::cout<<" "<<i;std::cout<<"\n";}std::cout.flush();
   if(p.p.empty()||unique==s.n||r+1==rounds)break;
   if(!s.refine(cuts,p.p,mode,add))break;
  }
  for(auto c:cuts)std::cout<<"cut "<<c.i<<" "<<c.l<<" "<<c.r<<" "<<c.exact<<"\n";
 }catch(std::exception&e){std::cerr<<e.what()<<"\n";return 3;}
 return 0;
}
