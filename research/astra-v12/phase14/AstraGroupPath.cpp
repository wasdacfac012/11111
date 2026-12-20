// Independent V14 group-count + layered path bound. No contest route output.
// C++17. All costs integer and nonnegative; threshold is inclusive.
#include <bits/stdc++.h>
using namespace std;
using I=long long; using U=uint32_t;
constexpr I FORB=-(1LL<<60), INF=(1LL<<60), LIMIT=40000000000000LL;
constexpr U CINF=UINT32_MAX;
struct Input {
 int n; vector<I>A,D; vector<int32_t>witness;
 I a(int i,int j)const{return A[i*(n+1)+j];}
 I d(int i,int t)const{return D[i*n+t];}
 bool read(string path){ifstream f(path,ios::binary);int32_t nn=0; f.read((char*)&nn,4); n=nn;if(n<1||n>500)return false;
  A.resize((n+1)*(n+1));D.resize(n*n);witness.resize(n);
  f.read((char*)A.data(),8*A.size());f.read((char*)D.data(),8*D.size());f.read((char*)witness.data(),4*n);
  if(!f)return false;for(I z:A)if(z!=FORB&&(z<0||z>LIMIT))return false;
  for(I z:D)if(z!=FORB&&(z<0||z>LIMIT))return false;
  return true;
 }
 I cost(const vector<int32_t>&p)const{I z=0;int last=n; for(int t=0;t<n;t++){if(a(last,p[t])==FORB||d(p[t],t)==FORB)return INF;z+=a(last,p[t])+d(p[t],t);last=p[t];}return a(last,n)==FORB?INF:z+a(last,n);}
};
// Layer t nodes indexed by task i. Prefix F includes current slot; B excludes.
struct Layer {
 const Input &in; int n; vector<I>F,B,node,arc; I base;
 Layer(const Input&in):in(in),n(in.n),F(n*n,INF),B(n*n,INF),node(n*n,INF),arc((n+1)*(n+1),INF){
  for(int j=0;j<n;j++)if(in.a(n,j)!=FORB&&in.d(j,0)!=FORB)F[j]=in.a(n,j)+in.d(j,0);
  for(int t=1;t<n;t++) {I* nxt=&F[t*n];const I*pr=&F[(t-1)*n];
   for(int i=0;i<n;i++)if(pr[i]<INF){const I *row=&in.A[i*(n+1)]; for(int j=0;j<n;j++)if(row[j]!=FORB&&pr[i]+row[j]<nxt[j])nxt[j]=pr[i]+row[j];}
   for(int j=0;j<n;j++)if(nxt[j]<INF&&in.d(j,t)!=FORB)nxt[j]+=in.d(j,t);else nxt[j]=INF;
  }
  for(int i=0;i<n;i++)if(in.d(i,n-1)!=FORB&&in.a(i,n)!=FORB)B[(n-1)*n+i]=in.a(i,n);
  for(int t=n-2;t>=0;t--){I*nxt=&B[(t+1)*n];vector<I>v(n,INF);for(int j=0;j<n;j++)if(nxt[j]<INF&&in.d(j,t+1)!=FORB)v[j]=nxt[j]+in.d(j,t+1);
   for(int i=0;i<n;i++)if(in.d(i,t)!=FORB){I b=INF;const I*row=&in.A[i*(n+1)];for(int j=0;j<n;j++)if(v[j]<INF&&row[j]!=FORB)b=min(b,row[j]+v[j]);B[t*n+i]=b;}
  }
  base=INF;for(int j=0;j<n;j++)if(F[j]<INF&&B[j]<INF)base=min(base,F[j]+B[j]);
  for(int t=0;t<n;t++)for(int i=0;i<n;i++)if(F[t*n+i]<INF&&B[t*n+i]<INF)node[i*n+t]=F[t*n+i]+B[t*n+i];
  for(int j=0;j<n;j++){arc[n*(n+1)+j]=node[j*n];arc[j*(n+1)+n]=node[j*n+n-1];}
  for(int t=1;t<n;t++){const I*pr=&F[(t-1)*n];vector<I>v(n,INF);for(int j=0;j<n;j++)if(B[t*n+j]<INF&&in.d(j,t)!=FORB)v[j]=B[t*n+j]+in.d(j,t);
   for(int i=0;i<n;i++)if(pr[i]<INF){const I*row=&in.A[i*(n+1)];I*ar=&arc[i*(n+1)];for(int j=0;j<n;j++)if(v[j]<INF&&row[j]!=FORB)ar[j]=min(ar[j],pr[i]+row[j]+v[j]);}
  }
 }
 // L0 shortest path by backward potentials; any tie is arbitrary.
 vector<int> path()const{vector<int>p;int last=n;for(int t=0;t<n;t++){I best=INF;int jb=-1;for(int j=0;j<n;j++)if(in.a(last,j)!=FORB&&in.d(j,t)!=FORB&&B[t*n+j]<INF){I z=in.a(last,j)+in.d(j,t)+B[t*n+j];if(z<best){best=z;jb=j;}}if(jb<0)throw "no path";p.push_back(jb);last=jb;}return p;}
};
// Binary search threshold and exact bipartite augment. Hopcroft-Karp.
int matching(const vector<I>&M,int n,I t){vector<int>mr(n,-1),mc(n,-1),dist(n);int k=0;while(1){queue<int>q;fill(dist.begin(),dist.end(),-1);for(int i=0;i<n;i++)if(mr[i]<0){q.push(i);dist[i]=0;}
 bool reached=false;while(!q.empty()){int i=q.front();q.pop();for(int j=0;j<n;j++)if(M[i*n+j]<=t){int h=mc[j];if(h<0)reached=true;else if(dist[h]<0){dist[h]=dist[i]+1;q.push(h);}}}if(!reached)return k;
 auto dfs=[&](auto&&self,int i)->bool{for(int j=0;j<n;j++)if(M[i*n+j]<=t){int h=mc[j];if(h<0||(dist[h]==dist[i]+1&&self(self,h))){mr[i]=j;mc[j]=i;return true;}}dist[i]=-1;return false;};
 int inc=0;for(int i=0;i<n;i++)if(mr[i]<0&&dfs(dfs,i))inc++;if(!inc)return k;k+=inc;if(k==n)return k;
 }}
I bottleneck(const vector<I>&M,int n){vector<I>v;for(I x:M)if(x<INF)v.push_back(x);sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());if(v.empty()||matching(M,n,v.back())<n)return INF;int l=0,r=v.size()-1;while(l<r){int m=l+(r-l)/2;if(matching(M,n,v[m])==n)r=m;else l=m+1;}return v[l];}
// Corridor graph stores only edges whose cheapest unconstrained full path is <= limit.
// Every edge cost is reduced by B potential: w' = w + B(v)-B(u) >= 0.
// For every original path in corridor: W = offset + sum w'. Graph is a DAG.
struct Edge{uint16_t from,to;U w;};
// Necessary group prefix occupancy using prefix/suffix maximum-match support.
// Process one new slot at a time; a maximum matching increases by at most one.
// Alternating DFS finds that augmentation from the new slot if it exists.
static vector<int> prefixCapacity(const vector<uint8_t>&support,const vector<int>&group,int n,int side,bool reverse){
 vector<int>mr(n,-1),seen(n),cap(n);int stamp=0,size=0;
 for(int k=0;k<n;k++){int t=reverse?n-1-k:k;stamp++;
  auto dfs=[&](auto&&self,int slot)->bool{for(int i=0;i<n;i++)if(group[i]==side&&support[i*n+slot]&&seen[i]!=stamp){seen[i]=stamp;if(mr[i]<0||self(self,mr[i])){mr[i]=slot;return true;}}return false;};
  size+=dfs(dfs,t);cap[t]=size;
 }return cap;
}
struct Corridor {
 int n; I offset; U cap; bool tooDense=false; size_t E=0; vector<vector<Edge>> edges;
 Corridor(const Layer&l,I bound,size_t maxEdges=10000000):n(l.n),offset(l.base),cap(0),edges(n+1){
  if(bound<offset||bound-offset>=CINF-1){tooDense=true;return;}cap=(U)(bound-offset);auto &in=l.in;
  auto add=[&](int t,int i,int j,I w){if(w<0||w>cap)throw "bad slack";edges[t].push_back({(uint16_t)i,(uint16_t)j,(U)w});E++;};
  for(int j=0;j<n;j++)if(l.node[j*n]<=bound)add(0,n,j,l.node[j*n]-offset);
  for(int t=1;t<n;t++){const I*pr=&l.F[(t-1)*n];const I*bp=&l.B[(t-1)*n];vector<I>v(n,INF);for(int j=0;j<n;j++)if(l.B[t*n+j]<INF&&in.d(j,t)!=FORB)v[j]=l.B[t*n+j]+in.d(j,t);
   for(int i=0;i<n;i++)if(pr[i]<INF&&bp[i]<INF&&pr[i]+bp[i]<=bound){const I*row=&in.A[i*(n+1)];for(int j=0;j<n;j++)if(v[j]<INF&&row[j]!=FORB&&pr[i]+row[j]+v[j]<=bound)add(t,i,j,row[j]+v[j]-bp[i]);}
   if(E>maxEdges){tooDense=true;return;}
  }
  for(int i=0;i<n;i++)if(l.node[i*n+n-1]<=bound)add(n,i,n,0);
 }
 // Exact shortest path on current stored graph; backward recompute gives choice witness.
 pair<U,vector<int>> path()const{vector<U>b((n+1)*(n+1),CINF);auto at=[&](int t,int i)->U&{return b[t*(n+1)+i];};at(n,n)=0;
  for(int t=n;t>=1;t--)for(auto e:edges[t])if(at(t,e.to)!=CINF&&(uint64_t)e.w+at(t,e.to)<=cap)at(t-1,e.from)=min(at(t-1,e.from),(U)(e.w+at(t,e.to)));
  U v=CINF;int jbest=-1;for(auto e:edges[0])if(at(0,e.to)!=CINF&&(uint64_t)e.w+at(0,e.to)<=cap&&e.w+at(0,e.to)<v){v=e.w+at(0,e.to);jbest=e.to;}
  vector<int>p;if(jbest<0)return {v,p};p.push_back(jbest);for(int t=1;t<n;t++){int nxt=-1;for(auto e:edges[t])if(e.from==p.back()&&at(t,e.to)!=CINF&&(uint64_t)e.w+at(t,e.to)==at(t-1,e.from)){nxt=e.to;break;}if(nxt<0)throw "bad backtrack";p.push_back(nxt);}return {v,p};
 }
 struct Result{U l;size_t oldE,newE;int K;bool infeasible;vector<int>p;};
 // Quota projection: exact minimum path respecting group K and prefix-window envelope.
 // Full backward table  (layer, task, count of group jobs visited including current).
 // Costs clipped at cap+1 (=CINF sentinel) because only certify original paths <=threshold.
 // For each current edge take minimum Bellman slack over all feasible q, additionally test
 // exact prefix feasibility under cap. True low-loss paths survive projection; cost >= offset+newcost.
 Result project(const vector<int>&group,bool change=true,bool hallEnvelope=false){
  int K=count(group.begin(),group.end(),1);if(K<1||K>=n)throw "bad group";int Q=K+1,S=(n+1)*Q;
  vector<int>ear(n,n),lat(n,-1);for(int t=0;t<n;t++)for(auto e:edges[t]){ear[e.to]=min(ear[e.to],t);lat[e.to]=max(lat[e.to],t);}
  vector<int>lo(n),hi(n);for(int t=0;t<n;t++){int gMust=0,gMay=0,hMust=0,hMay=0;for(int i=0;i<n;i++){(group[i]?gMust:hMust)+=lat[i]<=t;(group[i]?gMay:hMay)+=ear[i]<=t;}lo[t]=max(gMust,(t+1)-hMay);hi[t]=min(gMay,(t+1)-hMust);}
  if(hallEnvelope){vector<uint8_t>sup(n*n);for(int t=0;t<n;t++)for(auto e:edges[t])sup[e.to*n+t]=1;
   auto gp=prefixCapacity(sup,group,n,1,false),gs=prefixCapacity(sup,group,n,1,true),hp=prefixCapacity(sup,group,n,0,false),hs=prefixCapacity(sup,group,n,0,true);
   for(int t=0;t<n;t++){int suffixG=t+1<n?gs[t+1]:0,suffixH=t+1<n?hs[t+1]:0;lo[t]=max({lo[t],K-suffixG,t+1-hp[t]});hi[t]=min({hi[t],gp[t],t+1-(n-K-suffixH)});}
  }
  auto invalid=[&]()->Result{return {CINF,E,0,K,true,{}};};
  for(int i=0;i<n;i++)if(lat[i]<0)return invalid(); // true distinct path impossible
  vector<U>B((size_t)n*S,CINF);auto b=[&](int t,int i)->U*{return &B[(size_t)t*S+i*Q];};
  for(auto e:edges[n])if(lo[n-1]<=K&&hi[n-1]>=K)b(n-1,e.from)[K]=e.w<=cap?e.w:CINF;
  for(int t=n-1;t>=1;t--)for(auto e:edges[t]){U*dst=b(t-1,e.from),*src=b(t,e.to);int g=group[e.to];int l=max(lo[t-1],lo[t]-g),h=min(hi[t-1],hi[t]-g);l=max(l,0);h=min(h,K-g);
   for(int q=l;q<=h;q++)if(src[q+g]!=CINF&&(uint64_t)e.w+src[q+g]<=cap)dst[q]=min(dst[q],e.w+src[q+g]);}
  U L=CINF;int jbest=-1;for(auto e:edges[0]){int q=group[e.to];U z=b(0,e.to)[q];if(q>=lo[0]&&q<=hi[0]&&z!=CINF&&(uint64_t)e.w+z<=cap&&e.w+z<L){L=e.w+z;jbest=e.to;}}
  if(jbest<0)return invalid();
  vector<int>p={jbest};int q=group[jbest];for(int t=1;t<n;t++){int nxt=-1;for(auto e:edges[t])if(e.from==p.back()&&q+group[e.to]<=K){U z=b(t,e.to)[q+group[e.to]];if(z!=CINF&&(uint64_t)e.w+z==b(t-1,e.from)[q]){nxt=e.to;break;}}if(nxt<0)throw "quota backtrack";p.push_back(nxt);q+=group[nxt];}if(q!=K)throw "quota not met";
  Result res={L,E,E,K,false,p};if(!change)return res;
  // Stream prefix arrays; for each edge extract min slack among count states lying on a cap-feasible quota path.
  vector<U>prev(S,CINF),next(S,CINF);size_t newE=0;
  for(int t=0;t<=n;t++){
   vector<Edge>&es=edges[t];size_t wr=0;fill(next.begin(),next.end(),CINF);
   for(auto e:es){U slack=CINF;
    if(t==0){int g=group[e.to];U z=b(0,e.to)[g];if(g>=lo[0]&&g<=hi[0]&&z!=CINF&&(uint64_t)e.w+z<=cap){slack=e.w+z-L;next[e.to*Q+g]=min(next[e.to*Q+g],e.w);}}
    else if(t==n){U f=prev[e.from*Q+K],z=b(n-1,e.from)[K];if(f!=CINF&&z!=CINF&&(uint64_t)f+e.w<=cap){if(z>e.w)throw "negative tail slack";slack=e.w-z;}}
    else {int g=group[e.to];const U*fs=&prev[e.from*Q],*bs=b(t-1,e.from),*bt=b(t,e.to);U*ns=&next[e.to*Q];int l=max(lo[t-1],lo[t]-g),h=min(hi[t-1],hi[t]-g);l=max(l,0);h=min(h,K-g);
     for(int q=l;q<=h;q++)if(fs[q]!=CINF&&bs[q]!=CINF&&bt[q+g]!=CINF&&(uint64_t)fs[q]+e.w+bt[q+g]<=cap){U v=e.w+bt[q+g];if(v<bs[q])throw "negative middle slack";slack=min(slack,v-bs[q]);ns[q+g]=min(ns[q+g],fs[q]+e.w);}}
    if(slack!=CINF)es[wr++]={e.from,e.to,slack};
   }es.resize(wr);newE+=wr;prev.swap(next);
  }
  E=newE;offset+=L;cap-=L;res.newE=E;return res;
 }
};
int main(int argc,char**argv){if(argc<2)return 2;Input in;if(!in.read(argv[1]))return 3;auto start=chrono::steady_clock::now();auto tm=[&](){return chrono::duration<double>(chrono::steady_clock::now()-start).count();};
 Layer layer(in);if(layer.base==INF){cout<<"no generalized path\n";return 0;}I bn=bottleneck(layer.node,in.n),ba=bottleneck(layer.arc,in.n+1),gap=in.cost(in.witness);if(gap<INF&&(layer.base>gap||bn>gap||ba>gap))throw "bound violation";
 I best=max({layer.base,bn,ba});auto p=layer.path();vector<int>cnt(in.n);for(int i:p)cnt[i]++;int uniq=count_if(cnt.begin(),cnt.end(),[](int a){return a>0;});
 cout<<"base "<<layer.base<<" node_bn "<<bn<<" arc_bn "<<ba<<" witness "<<gap<<" uniq "<<uniq<<" time "<<tm()<<endl;
 if(argc<3||best==INF)return 0;I add=stoll(argv[2]);int K=argc>3?stoi(argv[3]):16,iters=argc>4?stoi(argv[4]):4;bool hallEnvelope=argc>5?stoi(argv[5])!=0:false; I target=min(gap,best+add);if(target<best||target-layer.base>=CINF-1){cout<<"target outside representable cap\n";return 0;}
 Corridor co(layer,target);cout<<"corridor "<<target<<" edges "<<co.E<<" tooDense "<<co.tooDense<<" time "<<tm()<<endl;if(co.tooDense)return 0;
 mt19937 rng(20261223);for(int itr=0;itr<iters;itr++){auto val=co.path();if(val.first==CINF){best=max(best,target+1);break;}fill(cnt.begin(),cnt.end(),0);for(int i:val.second)cnt[i]++;uniq=count_if(cnt.begin(),cnt.end(),[](int a){return a>0;});if(uniq==in.n)break;
  vector<int>group(in.n),miss;for(int i=0;i<in.n;i++)if(cnt[i]==0)miss.push_back(i);shuffle(miss.begin(),miss.end(),rng);int k=min((int)miss.size(),K);if(!k)break;for(int i=0;i<k;i++)group[miss[i]]=1;
  auto result=co.project(group,true,hallEnvelope);cout<<"iter "<<itr<<" K "<<k<<" uniq "<<uniq<<" add "<<result.l<<" offset "<<co.offset<<" oldE "<<result.oldE<<" newE "<<result.newE<<" inf "<<result.infeasible<<" time "<<tm()<<endl;
  if(result.infeasible){best=max(best,target+1);break;}best=max(best,co.offset);
  if(best>gap)throw "bound exceeds witness";
 }
 if(best>gap)throw "certification exceeds witness";cout<<"final "<<best<<" target "<<target<<" time "<<tm()<<endl;return 0;
}
