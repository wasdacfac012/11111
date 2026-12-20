#define main AstraGroupPath_main
#include "AstraGroupPath.cpp"
#undef main
struct TestCounts {long long distinct=0,rawpaths=0,quotapaths=0,corridorChecks=0,projections=0,infs=0,positive=0;} c;
static void fail(const char*s){cerr<<s<<endl;abort();}
int main(){mt19937 rng(20261223);for(int n=2;n<=6;n++)for(int it=0;it<120;it++){
 Input in;in.n=n;in.A.resize((n+1)*(n+1));in.D.resize(n*n);in.witness.resize(n);iota(in.witness.begin(),in.witness.end(),0);shuffle(in.witness.begin(),in.witness.end(),rng);
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)in.A[i*(n+1)+j]=(i==j||rng()%5==0)?FORB:rng()%25;
 for(auto &x:in.D)x=rng()%4==0?FORB:rng()%25;
 int last=n;for(int t=0;t<n;t++){int j=in.witness[t];if(in.A[last*(n+1)+j]==FORB)in.A[last*(n+1)+j]=rng()%25;if(in.D[j*n+t]==FORB)in.D[j*n+t]=rng()%25;last=j;}if(in.A[last*(n+1)+n]==FORB)in.A[last*(n+1)+n]=rng()%25;
 // Every repeat-permitted layered path, and every distinct one.
 vector<vector<int32_t>> routes;vector<I> val;I allMin=INF,distMin=INF;vector<int32_t>p(n);
 auto rec=[&](auto&&self,int t,int prev,I w)->void{if(t==n){if(in.a(prev,n)==FORB)return;w+=in.a(prev,n);c.rawpaths++;allMin=min(allMin,w);if(set<int32_t>(p.begin(),p.end()).size()==(size_t)n){routes.push_back(p);val.push_back(w);distMin=min(distMin,w);c.distinct++;}return;}for(int j=0;j<n;j++)if(in.a(prev,j)!=FORB&&in.d(j,t)!=FORB){p[t]=j;self(self,t+1,j,w+in.a(prev,j)+in.d(j,t));}};
 rec(rec,0,n,0);Layer layer(in);if(layer.base!=allMin)fail("base != exhaustive");I bn=bottleneck(layer.node,n),ba=bottleneck(layer.arc,n+1);if(max(bn,ba)>distMin)fail("bottleneck > exact distinct");
 for(int cut=0;cut<4;cut++){
  I target=(cut==0)?max(bn,ba):(cut==1)?distMin:in.cost(in.witness);Corridor co(layer,target);if(co.tooDense)fail("unexpected dense");
  for(int r=0;r<5;r++){bool hallEnvelope=cut==3;
   auto edgecost=[&](const vector<int32_t>&p)->I{I w=0;int prev=n;for(int t=0;t<=n;t++){int j=t==n?n:p[t];bool found=false;for(auto e:co.edges[t])if(e.from==prev&&e.to==j){found=true;w+=e.w;break;}if(!found)return INF;prev=j;}return w;};
   // Check every true low-target path still exists and original cost dominates reduced certificate.
   for(size_t i=0;i<routes.size();i++)if(val[i]<=target){I w=edgecost(routes[i]);if(w==INF||w+co.offset>val[i]||w>co.cap)fail("true low-cost path deleted or overcharged");c.corridorChecks++;}
   vector<int>g(n);for(int &i:g)i=rng()%2;int K=count(g.begin(),g.end(),1);if(K==0||K==n){fill(g.begin(),g.end(),0);g[rng()%n]=1;K=1;}
   vector<int>ear(n,n),lat(n,-1);for(int t=0;t<n;t++)for(auto e:co.edges[t]){ear[e.to]=min(ear[e.to],t);lat[e.to]=max(lat[e.to],t);}
   vector<int>lo(n),hi(n);for(int t=0;t<n;t++){int gm=0,gM=0,hm=0,hM=0;for(int i=0;i<n;i++){(g[i]?gm:hm)+=lat[i]<=t;(g[i]?gM:hM)+=ear[i]<=t;}lo[t]=max(gm,t+1-hM);hi[t]=min(gM,t+1-hm);}
   if(hallEnvelope){vector<uint8_t>sup(n*n);for(int t=0;t<n;t++)for(auto e:co.edges[t])sup[e.to*n+t]=1;
    auto brute=[&](int a,int b,int side){int v=0;auto run=[&](auto&&self,int t,int used,int cnt)->void{if(t>b){v=max(v,cnt);return;}self(self,t+1,used,cnt);for(int i=0;i<n;i++)if(g[i]==side&&sup[i*n+t]&&!(used>>i&1))self(self,t+1,used|1<<i,cnt+1);};run(run,a,0,0);return v;};
    for(int t=0;t<n;t++){lo[t]=max({lo[t],K-brute(t+1,n-1,1),t+1-brute(0,t,0)});hi[t]=min({hi[t],brute(0,t,1),t+1-(n-K-brute(t+1,n-1,0))});}
   }
   I qmin=INF;bool missing=any_of(lat.begin(),lat.end(),[](int x){return x<0;});
   // Independent DFS through explicit layer edges with quota. The missing-task test
   // certifies true infeasibility, not necessarily infeasibility of the quota relaxation.
   auto rc=[&](auto&&self,int t,int u,int cnt,I w)->void{if(t==n+1){if(cnt==K){qmin=min(qmin,w);c.quotapaths++;}return;}for(auto e:co.edges[t])if(e.from==u&&w+e.w<=co.cap){int cc=cnt+(t<n?g[e.to]:0);if(cc>K)continue;if(t<n&&(cc<lo[t]||cc>hi[t]))continue;self(self,t+1,e.to,cc,w+e.w);}};
   if(!missing)rc(rc,0,n,0,0);
   auto z=co.project(g,true,hallEnvelope);c.projections++;if(z.infeasible){if(qmin!=INF||distMin<=target)fail("false infeasible quota");c.infs++;break;}if(z.l!=qmin)fail("incorrect exact quota cost");if(z.l)c.positive++;
   for(size_t i=0;i<routes.size();i++)if(val[i]<=target){I w=edgecost(routes[i]);if(w==INF||w+co.offset>val[i]||w>co.cap)fail("post projection true low-cost path invalid");c.corridorChecks++;}
  }
 }
 }cout<<"cases 600 distinct "<<c.distinct<<" all_layer_paths "<<c.rawpaths<<" quota_paths "<<c.quotapaths<<" true_corridor_checks "<<c.corridorChecks<<" projections "<<c.projections<<" infeasible "<<c.infs<<" positive "<<c.positive<<" errors 0\n";
}
