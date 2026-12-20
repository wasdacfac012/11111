// V14 generic last divergence double assignment, incremental border insertion.
// Input: n, nonnegative root reduced losses A[(n+1)^2],D[n*n], zero-based witness[n].
// Output all conditional lower bounds on static path loss. Never emits contest solution.
#define main group_path_unused_main
#include "AstraGroupPath.cpp"
#undef main
struct GrowingMin {
 int cap,m=0;vector<I> c,u,v;vector<int> p,mate;I minval=0;
 GrowingMin(int n):cap(n+1),c((n+1)*(n+1),INF),u(n+1),v(n+1),p(n+1),mate(n+1){}
 I get(int i,int j)const{return c[i*cap+j];}
 I& at(int i,int j){return c[i*cap+j];}
 // Existing matching is tight. Feasible old dual + unmatched row/column -> single shortest augment.
 bool augment(int row,int forbiddenRow=0,int forbiddenCol=0){
  p[0]=row;vector<I>d(m+1,INF);vector<int>way(m+1);vector<uint8_t>seen(m+1);int j0=0;
  do{seen[j0]=1;int i=p[j0],j1=-1;I delta=INF;const I*cr=&c[i*cap];
   for(int j=1;j<=m;j++)if(!seen[j]){I w=cr[j];if(w!=INF&&!(i==forbiddenRow&&j==forbiddenCol)){I z=w-u[i]-v[j];if(z<0)throw logic_error("negative dual slack");if(z<d[j]){d[j]=z;way[j]=j0;}}if(d[j]<delta){delta=d[j];j1=j;}}
   if(j1<0)return false;
   for(int j=0;j<=m;j++)if(seen[j]){u[p[j]]+=delta;if(j)v[j]-=delta;}else if(d[j]!=INF)d[j]-=delta;
   j0=j1;
  }while(p[j0]);
  do{int j1=way[j0];p[j0]=p[j1];j0=j1;}while(j0);
  minval=0;for(int j=1;j<=m;j++){mate[p[j]]=j;minval+=get(p[j],j);}
  return true;
 }
 // Introduce row m+1 and col m+1 with all incident weights filled beforehand.
 bool grow(){int x=++m;I vnew=INF;for(int i=1;i<x;i++)if(get(i,x)!=INF)vnew=min(vnew,get(i,x)-u[i]);v[x]=vnew==INF?0:vnew;
  I unew=INF;for(int j=1;j<=x;j++)if(get(x,j)!=INF)unew=min(unew,get(x,j)-v[j]);if(unew==INF)return false;u[x]=unew;
  return augment(x);
 }
 // Condition by forbidding one cell only for this call, restoring the original optimal match and dual.
 I avoid(int row,int col){if(mate[row]!=col)return minval;
  auto U=u,V=v;auto P=p,Ma=mate;I old=minval;p[col]=0;
  I z=augment(row,row,col)?minval:INF;
  u.swap(U);v.swap(V);p.swap(P);mate.swap(Ma);minval=old;return z;
 }
 // Exact forced-column penalties for every candidate row, single dense Dijkstra.
 vector<I> forceColumn(int col)const{vector<I>dist(m+1,INF),out(m+1,INF);vector<uint8_t>seen(m+1);int root=p[col];dist[root]=0;
  for(int it=0;it<m;it++){int x=0;for(int i=1;i<=m;i++)if(!seen[i]&&(x==0||dist[i]<dist[x]))x=i;if(!x||dist[x]==INF)break;seen[x]=1;
   for(int y=1;y<=m;y++)if(!seen[y]){int j=mate[y];I w=get(x,j);if(w!=INF){I z=dist[x]+w-u[x]-v[j];if(z<dist[y])dist[y]=z;}}}
  for(int i=1;i<=m;i++)if(get(i,col)!=INF&&dist[i]!=INF)out[i]=minval+get(i,col)-u[i]-v[col]+dist[i];return out;
 }
 bool valid()const{I z=0;vector<int> seen(m+1);for(int j=1;j<=m;j++){int i=p[j];if(i<1||i>m||seen[i]++||mate[i]!=j||get(i,j)==INF||u[i]+v[j]!=get(i,j))return false;z+=get(i,j);}for(int i=1;i<=m;i++)for(int j=1;j<=m;j++)if(get(i,j)!=INF&&u[i]+v[j]>get(i,j))return false;return z==minval;}
};
struct LastBound {int t;I arc,slot,suffix,avoid,lb;};
static I normalize(I x){return x==FORB?INF:x;}
// Row order: dummy, w0,w1,... ; column order: w0,w1,...,dummy.
// At prefix t, include rows [dummy,w0..w(t-1)] and cols [w0..w(t-1),w(t)].
// The old tail column becomes a regular prefix column at the next border. No weights change.
vector<LastBound> lastBounds(const Input&in,bool audit=false,const vector<I>&extraSuffix={},const vector<I>&bridge={}){
 int n=in.n;const auto&w=in.witness;vector<int> uniq(n);for(int x:w)if(x<0||x>=n||uniq[x]++)throw logic_error("witness not permutation");if(in.cost(w)==INF)throw logic_error("witness forbidden");
 GrowingMin a(n+1),d(n);auto row=[&](int i){return i==1?n:(int)w[i-2];};auto col=[&](int j){return j==n+1?n:(int)w[j-1];};
 for(int i=1;i<=n+1;i++)for(int j=1;j<=n+1;j++)a.at(i,j)=normalize(in.a(row(i),col(j)));
 for(int i=1;i<=n;i++)for(int t=1;t<=n;t++)d.at(i,t)=normalize(in.d(w[i-1],t-1));
 // suffix[t] includes fixed task slot losses from t onward and all arcs starting there.
 vector<I>suffix(n+1);for(int t=n-1;t>=0;t--)suffix[t]=suffix[t+1]+in.d(w[t],t)+in.a(w[t],t+1<n?w[t+1]:n);
 if(!a.grow())throw logic_error("initial arc infeasible");vector<LastBound>r;
 for(int t=1;t<=n;t++){if(!a.grow()||!d.grow())throw logic_error("unconditioned AP infeasible");if(audit&&(!a.valid()||!d.valid()))throw logic_error("AP invalid");
  auto all=a.forceColumn(t+1);I z=INF;
  for(int i=2;i<=t;i++)if(all[i]!=INF){I b=bridge.empty()?0:bridge[t*n+w[i-2]];if(b!=INF)z=min(z,all[i]+b);}
  I suf=suffix[t]+(extraSuffix.empty()?0:extraSuffix[t]);I lb=z==INF?INF:z+d.minval+suf;if(audit&&(!a.valid()||!d.valid()))throw logic_error("restore invalid");
  r.push_back({t,a.minval,d.minval,suf,z,lb});}
 return r;
}
#ifndef LAST_AP_NOMAIN
int main(int argc,char**argv){if(argc<2)return 2;Input in;if(!in.read(argv[1]))return 3;I cutoff=argc>2?stoll(argv[2]):in.cost(in.witness);vector<I> extra,bridge;
 ifstream f(argv[1],ios::binary);f.seekg(4+8*(in.A.size()+in.D.size())+4*in.n);I storedCutoff;if(f.read((char*)&storedCutoff,8)){extra.resize(in.n+1);bridge.resize((in.n+1)*in.n);f.read((char*)extra.data(),extra.size()*8);f.read((char*)bridge.data(),bridge.size()*8);if(!f)return 4;if(argc<=2)cutoff=storedCutoff;}
 auto start=chrono::steady_clock::now();auto r=lastBounds(in,false,extra,bridge);int prune=0,inf=0,staticprune=0;I wit=in.cost(in.witness);
 cout<<"t,arc,slot,suffix,arc_avoid,conditional_loss,pruned_at_cutoff,pruned_at_static_witness\n";
 for(auto x:r){bool p=x.lb==INF||x.lb>=cutoff;bool q=x.lb==INF||x.lb>=wit;prune+=p;staticprune+=q;inf+=x.lb==INF;cout<<x.t<<","<<x.arc<<","<<x.slot<<","<<x.suffix<<","<<x.avoid<<","<<x.lb<<","<<p<<","<<q<<"\n";}
 cerr<<"n "<<in.n<<" static_witness "<<wit<<" cutoff "<<cutoff<<" pruned "<<prune<<" pruned_static "<<staticprune<<" infeasible "<<inf<<" sec "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"\n";
 return 0;}
#endif
