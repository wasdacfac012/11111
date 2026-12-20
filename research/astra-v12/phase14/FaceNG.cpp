// Exact ng-memory layered path relaxation, rank-indexed dynamic neighborhoods.
// Based on DSSR/NG literature concept, independent implementation.
// Input reduced-cost matrices (FaceDSSR format); output relaxed paths only.
#define main face_dssr_unused_main
#include "FaceDSSR.cpp"
#undef main
using List=std::vector<int>;
struct NG{
 Solver s;int n,K,M;std::vector<List>N;
 NG(std::string file,int width):s(file,width),n(s.n),K(width),M(1<<K),N(n*n){}
 int bit(const List&h,int i)const{auto p=std::find(h.begin(),h.end(),i);return p==h.end()?0:1<<(p-h.begin());}
 bool addCycle(const List&p,int a,int b){
  int i=p[a];
  for(int t=a;t<b;++t){const auto&h=N[t*n+p[t]];if(h.size()>=size_t(K)&&!bit(h,i))return false;}
  bool changed=false;
  for(int t=a;t<b;++t){auto&h=N[t*n+p[t]];if(!bit(h,i)){h.push_back(i);changed=true;}}
  return changed;
 }
 // For each repeated task, preserve it on the witnessed cycle through all
 // intermediate states. Distinct true paths never violate this memory.
 int refine(const List&p,int lim){
  List last(n,-1);std::vector<std::pair<int,int>>v;
  for(int t=0;t<n;++t){int i=p[t];if(last[i]>=0)v.push_back({last[i],t});last[i]=t;}
  std::sort(v.begin(),v.end(),[](auto a,auto b){return std::make_pair(a.second-a.first,a.first)<std::make_pair(b.second-b.first,b.first);});
  int k=0;for(auto [a,b]:v)if(addCycle(p,a,b)&&++k>=lim)break;
  return k;
 }
 Path run(I B)const{
  auto st=std::chrono::steady_clock::now();Path q;
  std::vector<I>prev(n*M,INF),next(n*M,INF);
  std::vector<int>parent((size_t)n*n*M,-1),live;
  std::vector<int>remap(M);
  auto cap=[&](int t,int j)->I{return s.H[t*n+j]==INF?-1:B-s.H[t*n+j];};
  for(int j:s.slots[0])if(s.a(n,j)!=FORB&&s.a(n,j)+s.d(j,0)<=cap(0,j)){
   prev[j*M+bit(N[j],j)]=s.a(n,j)+s.d(j,0);
  }
  for(int t=1;t<n;++t){
   std::fill(next.begin(),next.end(),INF);
   auto pp=parent.data()+(size_t)t*n*M;
   for(int i:s.slots[t-1]){
    auto src=prev.data()+i*M;const auto&from=N[(t-1)*n+i];int z=1<<from.size();
    live.clear();I mn=INF;int arg=-1;
    for(int m=0;m<z;++m)if(src[m]!=INF){live.push_back(m);if(src[m]<mn){mn=src[m];arg=m;}}
    q.states+=live.size();if(live.empty())continue;
    const I*row=s.A.data()+i*(n+1);
    // best allowed label after excluding a known memory bit
    I best[7];int par[7];for(size_t k=0;k<from.size();++k){best[k]=INF;par[k]=-1;
     for(int m:live)if(!(m&(1<<k))&&src[m]<best[k]){best[k]=src[m];par[k]=m;}}
    for(int j:s.slots[t]){
     ++q.arcs;if(row[j]==FORB||s.H[t*n+j]==INF)continue;
     I w=row[j]+s.d(j,t),cutoff=cap(t,j)-w;if(mn>cutoff)continue;
     const auto&to=N[t*n+j];int forbid=bit(from,j),add=bit(to,j),share=0,mp[7];
     if(forbid){int k=__builtin_ctz((unsigned)forbid);if(best[k]>cutoff)continue;}
     for(size_t k=0;k<from.size();++k){mp[k]=bit(to,from[k]);share|=mp[k];}
     ++q.accepted;
     auto dst=next.data()+j*M;auto tp=pp+j*M;
     if(!share){
      // All feasible predecessors map to the same next mask.
      int m=arg;if(forbid)m=par[__builtin_ctz((unsigned)forbid)];
      if(m>=0){I v=src[m]+w;if(v<dst[add]){dst[add]=v;tp[add]=i*M+m;}}
      ++q.loops;
     }else{
      q.loops+=live.size();
      for(int m:live){
       if((m&forbid)||src[m]>cutoff)continue;
       int k=add;for(int h=m;h;h&=h-1)k|=mp[__builtin_ctz((unsigned)h)];
       I v=src[m]+w;if(v<dst[k]){dst[k]=v;tp[k]=i*M+m;}
      }
     }
    }
   }
   prev.swap(next);
  }
  I best=B+1;int node=-1;
  for(int i:s.slots[n-1])if(s.a(i,n)!=FORB)for(int m=0;m<(1<<N[(n-1)*n+i].size());++m)if(prev[i*M+m]!=INF){
    I v=prev[i*M+m]+s.a(i,n);if(v<best){best=v;node=i*M+m;}
  }
  q.value=best;
  if(node>=0){
   q.p.resize(n);for(int t=n-1;t>=0;--t){if(node<0)throw std::runtime_error("ng trace");q.p[t]=node/M;if(t)node=parent[(size_t)t*n*M+node];}
   I val=0;int i=n,m=0;const List*before=nullptr;
   for(int t=0;t<n;++t){int j=q.p[t];val+=s.a(i,j)+s.d(j,t);const auto&h=N[t*n+j];int newm=bit(h,j);
    if(before){if(m&bit(*before,j))throw std::runtime_error("ng violation");
     for(int k=m;k;k&=k-1)newm|=bit(h,(*before)[__builtin_ctz((unsigned)k)]);}
    m=newm;before=&h;i=j;
   }
   val+=s.a(i,n);if(val!=best)throw std::runtime_error("ng trace val");
  }
  q.sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-st).count();return q;
 }
};
int main(int argc,char**argv){
 // input K B rounds max_add [initial_memory_file]
 if(argc<6||argc>7)return 2;
 try{
  NG ng(argv[1],std::stoi(argv[2]));I B=std::stoll(argv[3]);int rounds=std::stoi(argv[4]),lim=std::stoi(argv[5]);
  if(B<0)B=(I)std::min<__int128>(INF/8-1,std::max<__int128>(1000,(__int128)ng.s.base*(-(__int128)B)));
  if(B<0||B>=INF/8)throw std::runtime_error("B range");
  if(argc==7){std::ifstream f(argv[6]);int t,i,k;while(f>>t>>i>>k){
   if(t<0||t>=ng.n||i<0||i>=ng.n||k<0||k>=ng.n)throw std::runtime_error("bad ng file");
   auto&h=ng.N[t*ng.n+i];if(ng.bit(h,k)||h.size()>=size_t(ng.K))throw std::runtime_error("bad ng file width");h.push_back(k);
  }}
  auto start=std::chrono::steady_clock::now();I prev=0;std::cout<<"base "<<ng.s.base<<"\n";
  for(int r=0;r<rounds;++r){
   Path q=ng.run(B);if(q.value<prev)throw std::runtime_error("ng nonmonotonic");prev=q.value;
   List u=q.p;std::sort(u.begin(),u.end());int unique=std::unique(u.begin(),u.end())-u.begin();
   size_t cells=0;for(auto&h:ng.N)cells+=h.size();
   std::cout<<"round "<<r<<" "<<cells<<" "<<B<<" "<<q.value<<" "<<unique<<" "<<q.sec<<" "<<q.arcs<<" "<<q.accepted<<" "<<q.states<<" "<<q.loops<<"\n";
   if(!q.p.empty()){std::cout<<"path";for(int i:q.p)std::cout<<" "<<i;std::cout<<"\n";}std::cout.flush();
   if(q.p.empty()||unique==ng.n||r+1==rounds)break;
   if(!ng.refine(q.p,lim))break;
  }
  for(int t=0;t<ng.n;++t)for(int i=0;i<ng.n;++i)for(int k:ng.N[t*ng.n+i])std::cout<<"memory "<<t<<" "<<i<<" "<<k<<"\n";
 }catch(std::exception&e){std::cerr<<e.what()<<"\n";return 3;}
}
