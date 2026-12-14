#include <bits/stdc++.h>
using namespace std;
namespace routing {
using Money = long long;
using Order = vector<int>;
using Clock = chrono::steady_clock;
constexpr int Max = 501;
constexpr Money INF = (1LL<<61);
constexpr double RiskPrice = 2e-6;
const auto start = Clock::now();
double limit = 4.30;
double elapsed() { return chrono::duration<double>(Clock::now()-start).count(); }
uint64_t state = 20261208;
unsigned randomWord() {
 state ^= state >> 12;
 state ^= state << 25;
 state ^= state >> 27;
 return (state * 2685821657736338717ULL) >> 32;
}
int choose(int count) { return (uint64_t(randomWord())*count)>>32; }
double uniform() { return (randomWord()+0.5)/4294967296.; }
struct Reader {
 char buffer[65536];
 size_t offset=0, size=0;
 int next() {
   if (offset == size) {
     size=fread(buffer,1,sizeof buffer,stdin);
     offset=0;
     if (!size) return -1;
   }
   return buffer[offset++];
 }
 Money number(bool fixed=false) {
   int c=next();
   while (c>=0 && c<=' ') c=next();
   Money value=0;
   while (c>='0' && c<='9') {
     value=10*value+c-'0';
     c=next();
   }
   if (!fixed) return value;
   value*=1000;
   if (c=='.') {
     int place=100;
     for (c=next(); c>='0' && c<='9'; c=next(),place/=10)
       value+=place*(c-'0');
   }
   return value;
 }
} input;
struct Link {
 int gain=0, risk=0;
 Link operator+(Link b) const { return {gain+b.gain,risk+b.risk}; }
 Link operator-(Link b) const { return {gain-b.gain,risk-b.risk}; }
};
struct Load {
 Money tokens=0, price=0;
 Load operator+(Load b) const { return {tokens+b.tokens,price+b.price}; }
 Load operator-(Load b) const { return {tokens-b.tokens,price-b.price}; }
};
Money reverseCost(Load a, Load b) { return b.tokens*a.price-a.tokens*b.price; }
int n, quality, firstPos[Max], lastPos[Max];
Money budget, fixedBill;
double invBudget;
Load job[Max];
Link arc[Max][Max];
Order before[Max], after[Max], topo;
bitset<Max> ancestors[Max], descendants[Max];
bool unrestricted=true, flat=true;
struct Result {
 Money bill=INF;
 Link edges;
 double utility() const {
   return log(max(1e-100, double(quality+edges.gain))) - bill*invBudget - edges.risk*RiskPrice;
 }
 bool beats(const Result& other) const {
   if (bill==INF) return false;
   if (bill>budget || other.bill>budget) return bill<other.bill;
   return utility()>other.utility()+1e-13;
 }
};
Result incumbent, cheapest;
Order answer, backup;
bool readProblem() {
 n=input.number();
 if (n<1 || n>=Max) return false;
 Money initial=input.number();
 budget=input.number();
 invBudget=1./budget;
 for (int i=0;i<n;++i) {
   quality+=input.number(true);
   job[i]={input.number(),input.number()};
   fixedBill+=initial*job[i].price+input.number()*job[i].tokens;
   if (reverseCost(job[i],job[0])) flat=false;
 }
 for (int i=0;i<n;++i) for (int j=0;j<n;++j) arc[i][j].gain=input.number(true);
 for (int i=0;i<n;++i) for (int j=0;j<n;++j) arc[i][j].risk=input.number(true);
 int m=input.number();
 unrestricted=(m==0);
 while (m--) {
   int u=input.number()-1, v=input.number()-1;
   after[u].push_back(v);
   before[v].push_back(u);
 }
 vector<int> degree(n);
 for (int u=0;u<n;++u) {
   firstPos[u]=input.number()-1;
   lastPos[u]=input.number()-1;
   unrestricted &= firstPos[u]==0 && lastPos[u]==n-1;
   degree[u]=before[u].size();
   if (!degree[u]) topo.push_back(u);
 }
 for (int i=0;i<n;++i) {
   if (i>=int(topo.size())) return false;
   int u=topo[i];
   firstPos[u]=max(firstPos[u],int(ancestors[u].count()));
   for (int v:after[u]) {
     ancestors[v]|=ancestors[u];
     ancestors[v].set(u);
     firstPos[v]=max(firstPos[v],firstPos[u]+1);
     if (!--degree[v]) topo.push_back(v);
   }
 }
 for (int i=n-1;i>=0;--i) {
   int v=topo[i];
   lastPos[v]=min(lastPos[v],n-1-int(descendants[v].count()));
   for (int u:before[v]) {
     descendants[u]|=descendants[v];
     descendants[u].set(v);
     lastPos[u]=min(lastPos[u],lastPos[v]-1);
   }
   if (lastPos[v]<firstPos[v]) return false;
 }
 return true;
}
Result evaluate(const Order& path) {
 if (int(path.size())!=n) return {};
 Result value{fixedBill,{}};
 Money context=0;
 bitset<Max> seen;
 int last=n;
 for (int k=0;k<n;++k) {
   int u=path[k];
   if (u<0 || u>=n || seen[u] || firstPos[u]>k || lastPos[u]<k) return {};
   for (int v:before[u]) if (!seen[v]) return {};
   seen.set(u);
   value.bill+=context*job[u].price;
   context+=job[u].tokens;
   value.edges=value.edges+arc[last][u];
   last=u;
 }
 return value;
}
void retain(const Order& path) {
 Result v=evaluate(path);
 if (v.bill<cheapest.bill) {
   cheapest=v;
   backup=path;
 }
 if (v.beats(incumbent)) {
   incumbent=v;
   answer=path;
 }
}
bool smallProblem() {
 if (n>20) return false;
 const int all=(1<<n)-1;
 vector<int> required(n), allowed(n), amount(all+1);
 vector<Money> tail(all+1,INF);
 for (int u=0;u<n;++u) {
   for (int v:before[u]) required[u]|=1<<v;
   for (int i=firstPos[u];i<=lastPos[u];++i) allowed[i]|=1<<u;
 }
 for (int mask=1;mask<=all;++mask)
   amount[mask]=amount[mask&(mask-1)]+job[__builtin_ctz(mask)].tokens;
 tail[all]=0;
 for (int mask=all-1;mask>=0;--mask) {
   for (int s=allowed[__builtin_popcount(mask)]&~mask;s;s&=s-1) {
     int u=__builtin_ctz(s);
     if (!(required[u]&~mask))
       tail[mask]=min(tail[mask],tail[mask|(1<<u)]+amount[mask]*job[u].price);
   }
 }
 Order order;
 int mask=0;
 for (int k=0;k<n;++k) {
   for (int s=allowed[k]&~mask;s;s&=s-1) {
     int u=__builtin_ctz(s), next=mask|(1<<u);
     if (!(required[u]&~mask) && tail[mask]==tail[next]+amount[mask]*job[u].price) {
       order.push_back(u);
       mask=next;
       break;
     }
   }
 }
 retain(order);
 if (n>11) return false;
 order.clear();
 bool done=true;
 int calls=0;
 auto dfs=[&](auto&& visit,int used,Result cur,int prev)->void {
   if ((++calls&4095)==0 && elapsed()>limit*.55) done=false;
   if (!done) return;
   if (used==all) {
     if (cur.beats(incumbent)) retain(order);
     return;
   }
   for (int s=allowed[order.size()]&~used;s;s&=s-1) {
     int u=__builtin_ctz(s),next=used|(1<<u);
     Money bill=cur.bill+amount[used]*job[u].price;
     if (required[u]&~used || bill+tail[next]>budget) continue;
     order.push_back(u);
     visit(visit,next,{bill,cur.edges+arc[prev][u]},u);
     order.pop_back();
     if (!done) break;
   }
 };
 dfs(dfs,0,{fixedBill,{}},n);
 return done;
}
Order schedule(const Order& hint, bool backwards, double focus) {
 vector<int> due(n),release(n),slack(n),degree(n),rank(n);
 for (int k=0;k<n;++k) {
   int u=hint[k];
   rank[u]=backwards?n-1-k:k;
   release[u]=backwards?n-1-lastPos[u]:firstPos[u];
   due[u]=backwards?n-1-firstPos[u]:lastPos[u];
   ++slack[due[u]];
   degree[u]=(backwards?after[u]:before[u]).size();
 }
 for (int i=0,total=0;i<n;++i) {
   total+=slack[i];
   slack[i]=i+1-total;
 }
 Order result;
 int last=n;
 double scale=max(1.,quality+80000.*(n-1));
 for (int i=0;i<n;++i) {
   int bound=i;
   while (bound<n && slack[bound]>0) ++bound;
   int pick=-1;
   double best=-1e100;
   for (int u=0;u<n;++u) {
     if (degree[u] || release[u]>i || due[u]>bound) continue;
     Link edge=backwards?arc[u][last]:arc[last][u];
     double bid=-double(rank[u])/n;
     if (focus>0)
       bid+=focus*(n*(edge.gain/scale-RiskPrice*edge.risk)+.04*uniform());
     if (bid>best) {best=bid;pick=u;}
   }
   if (pick<0) return {};
   degree[pick]=-1;
   for (int v:(backwards?before[pick]:after[pick])) --degree[v];
   for (int j=i+1;j<due[pick];++j) --slack[j];
   result.push_back(pick);
   last=pick;
 }
 if (backwards) reverse(result.begin(),result.end());
 return result;
}
Order cover(bool backwards=false) {
 Order parent(n,-1),visited(n,-1);
 auto augment=[&](auto&& self,int u,int stamp)->bool {
   for (int v:(backwards?before[u]:after[u])) if (visited[v]!=stamp) {
     visited[v]=stamp;
     if (parent[v]<0 || self(self,parent[v],stamp)) {
       parent[v]=u;
       return true;
     }
   }
   return false;
 };
 for (int u:topo) augment(augment,u,u);
 return parent;
}
Order contract(Order parent,bool backwards,bool& unique) {
 vector<Load> size(job,job+n);
 vector<Order> blocks(n);
 for (int i=0;i<n;++i) blocks[i]={i};
 Order route;
 unique=true;
 for (int left=n;left;--left) {
   int u=-1;
   bool tie=false;
   for (int v=0;v<n;++v) if (!blocks[v].empty()) {
     Money diff=u<0?0:reverseCost(size[u],size[v]);
     if (u<0 || (backwards?diff>0:diff<0)) {
       u=v;
       tie=false;
     } else if (!diff) tie=true;
   }
   if (tie) unique=false;
   auto& dest=parent[u]<0?route:blocks[parent[u]];
   dest.insert(dest.end(),blocks[u].begin(),blocks[u].end());
   blocks[u].clear();
   if (parent[u]>=0) size[parent[u]]=size[parent[u]]+size[u];
   for (int& p:parent) if (p==u) p=parent[u];
 }
 if (backwards) reverse(route.begin(),route.end());
 return route;
}
void interleave(const Order& a,const Order& b,double deadline,int rounds) {
 if (a.empty() || b.empty() || elapsed()>=deadline) return;
 const Order* line[2]={&a,&b};
 int side[Max], where[Max], required[Max]={};
 int count[2]={int(a.size()),int(b.size())};
 Money tokens[2][Max]={};
 for (int s=0;s<2;++s) for (int j=0;j<count[s];++j) {
   int u=(*line[s])[j];
   side[u]=s;
   where[u]=j;
   tokens[s][j+1]=tokens[s][j]+job[u].tokens;
 }
 for (int u=0;u<n;++u) for (int p:before[u]) {
   if (side[u]!=side[p]) required[u]=max(required[u],where[p]+1);
   else if (where[p]>=where[u]) return;
 }
 const int stride=count[1]+1, total=(count[0]+1)*stride;
 struct Step { Money extra; int u, to; };
 struct Cell {
   Money low=INF;
   Step move[2];
   int degree=0;
 };
 vector<Cell> grid(total);
 grid.back().low=0;
 for (int i=count[0];i>=0;--i) {
   for (int j=count[1];j>=0;--j) {
     const int pos=i+j,at=i*stride+j;
     auto& state=grid[at];
     for (int s=0;s<2;++s) {
       int index=s?j:i;
       if (index==count[s]) continue;
       int u=(*line[s])[index],to=at+(s?1:stride);
       if (pos<firstPos[u] || pos>lastPos[u] || required[u]>pos-index || grid[to].low==INF) continue;
       Money cost=job[u].price*(tokens[0][i]+tokens[1][j])+grid[to].low;
       state.low=min(state.low,cost);
       state.move[state.degree++]={cost,u,to};
     }
     for (int k=0;k<state.degree;++k) state.move[k].extra-=state.low;
   }
 }
 if (grid[0].low==INF) return;
 Money allowance=budget-fixedBill-grid[0].low;
 Order path;
 for (int at=0;at!=total-1;) {
   const auto& cell=grid[at];
   const Step& move=cell.move[cell.move[0].extra!=0];
   path.push_back(move.u);
   at=move.to;
 }
 retain(path);
 if (allowance<0) return;
 vector<array<double,2>> value(total);
 double weight=1,low=1,high=0;
 for (int it=0;it<rounds && elapsed()<deadline;++it) {
   double scale=max(1,quality+incumbent.edges.gain);
   auto edge=[&](int u,int v) { return arc[u][v].gain/scale-arc[u][v].risk*RiskPrice; };
   for (int at=total-2;at>=0;--at) {
     const auto& cell=grid[at];
     for (int k=0;k<cell.degree;++k) {
       const Step& x=cell.move[k];
       const auto& child=grid[x.to];
       double future=child.degree ? -1e100:0.;
       for (int h=0;h<child.degree;++h)
         future=max(future,edge(x.u,child.move[h].u)+value[x.to][h]);
       value[at][k]=future-weight*x.extra*invBudget;
     }
   }
   int last=n;
   Money available=allowance;
   path.clear();
   bool constrained=false;
   for (int at=0;at!=total-1;) {
     auto& cell=grid[at];
     int k=0;
     if (cell.degree==2) {
       k=value[at][1]+edge(last,cell.move[1].u)>value[at][0]+edge(last,cell.move[0].u);
       if (cell.move[k].extra>available) {
         constrained=true;
         k^=1;
       }
     }
     auto x=cell.move[k];
     available-=x.extra;
     last=x.u;
     path.push_back(last);
     at=x.to;
   }
   retain(path);
   if (constrained) low=weight;
   else if (weight>1) high=weight;
   else if (quality+incumbent.edges.gain==scale) break;
   else continue;
   weight=high?sqrt(low*high):low*6;
   if (high && high<1.00001*low) break;
 }
}
// Three-chain prefix DP. Two rolling planes, one predecessor byte per end.
bool weave(Order roots,const Order& next){
 int a[3][Max],l[3]={},id[Max],at[Max],need[Max][3]={};
 Money sum[3][Max]={};
 for(int j=0;j<3;j++){
 a[j][0]=n;
 for(int u=roots[j];u>=0;u=next[u]){
  int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
  sum[j][h]=sum[j][h-1]+job[u].tokens;
 }
 }
 for(int u=0;u<n;u++)for(int v:before[u])
 need[u][id[v]]=max(need[u][id[v]],at[v]);
 int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
 vector<array<unsigned char,3>> from(N);
 vector<array<double,3>> dp(M);
 double scale=max(1,quality+70000*(n-1)),price=1;
 for(int pass=0;pass<9&&elapsed()<limit*.55;pass++){
 int x[3];
 for(int z=1;z<N;z++){
  if(!(z&32767)&&elapsed()>limit*.65)return false;
  x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
  int k=x[0]+x[1]+x[2]-1;
  Money t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
  for(int i=0;i<3;i++){
   double &best=dp[z%M][i];best=-1e90;
   int u=a[i][x[i]];
   if(u==n||k<firstPos[u]||k>lastPos[u])continue;
   if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
   auto &p=dp[(z-s[i])%M];
   for(int j=0;j<3;j++){
    Link e=arc[a[j][x[j]-(i==j)]][u];
    double d=(!k?0:p[j])+e.gain/scale-e.risk*RiskPrice;
    if(d>best){best=d;from[z][i]=j;}
   }
   best-=(t-job[u].tokens)*job[u].price*invBudget*price;
  }
 }
 auto &v=dp[(N-1)%M];
 int i=max_element(v.begin(),v.end())-v.begin();
 if(v[i]<-1e80)return false;
 Order q(n);
 for(int z=N-1,k=n;z;){
  q[--k]=a[i][x[i]--];
  int j=from[z][i];z-=s[i];i=j;
 }
 Result r=evaluate(q);retain(q);
 if(r.bill>budget){price*=10;continue;}
 if(price>1)return false;
 if(scale==quality+r.edges.gain)return true;
 scale=max(1,quality+r.edges.gain);
 }
 return false;
}
bool initialize() {
 Order priority=topo;
 stable_sort(priority.begin(),priority.end(),[](int x,int y){return lastPos[x]<lastPos[y];});
 retain(schedule(priority,false,0));
 retain(topo);
 if (n==1 || equal(firstPos,firstPos+n,lastPos)) return incumbent.bill<=budget;
 if (smallProblem()) return true;
 Order parent=cover();
 Order next(n,-1),roots;
 for (int u=0;u<n;++u) {
   if (parent[u]<0) roots.push_back(u);
   else next[parent[u]]=u;
 }
 if (roots.size()==1) return incumbent.bill<=budget;
 if (roots.size()==3 && weave(roots,next)) return true;
 if (roots.size()==2) {
   Order line[2];
   for (int s=0;s<2;++s)
     for (int u=roots[s];u>=0;u=next[u]) line[s].push_back(u);
   interleave(line[0],line[1],min(limit*.65,elapsed()+.25),22);
 }
 if (flat) return false;
 Order rank(n);
 for (int k=0;k<n;++k) rank[topo[k]]=k;
 for (int mode=0;mode<14 && elapsed()<limit*.25;++mode) {
   bool back=mode%2;
   Order forest(n,-1);
   if (mode==0) forest=parent;
   else if (mode==1) forest=cover(true);
   else for (int u=0;u<n;++u) {
     const auto& options=back?after[u]:before[u];
     for (int p:options) {
       int& old=forest[u];
       if (old<0 || (back?rank[p]<rank[old]:rank[p]>rank[old])) old=p;
     }
   }
   bool unique=false;
   Order path=contract(forest,back,unique);
   for (int i=0;i<n;++i) rank[path[i]]=i;
   Result v=evaluate(path);
   retain(path);
   if (v.bill==budget && unique) return true;
   if (v.bill>budget) {
     retain(schedule(path,back,0));
     retain(schedule(path,!back,0));
   }
   if (incumbent.bill<=budget && mode>=2) break;
 }
 stable_sort(priority.begin(),priority.end(),[](int x,int y){return reverseCost(job[x],job[y])>0;});
 retain(schedule(priority,false,0));
 retain(schedule(priority,true,0));
 return false;
}
bool fixedOptimal=false;
Order matching(double scale,double price,double noise,double until,const vector<Order>& pieces={}) {
 const bool reduced=!pieces.empty();
 int m=reduced?int(pieces.size()):n+1;
 auto expand=[&](const Order& next) {
   Order path;
   path.reserve(n);
   for (int u=next[m-1];u!=m-1;u=next[u]) {
     if (!reduced) path.push_back(u);
     else path.insert(path.end(),pieces[u].begin(),pieces[u].end());
   }
   return path;
 };
 vector<double> costs(m*m);
 auto cost=[&](int u,int v)->double& { return costs[u*m+v]; };
 for (int u=0;u<m;++u) for (int v=0;v<m;++v) {
   if (u==v) {cost(u,v)=1e10;continue;}
   if (reduced) {
     Link e=arc[pieces[u].back()][pieces[v].front()];
     cost(u,v)=RiskPrice*e.risk-e.gain/scale;
     continue;
   }
   double w=RiskPrice*arc[u][v].risk-arc[u][v].gain/scale;
   if (u<n && v<n) {
     if (ancestors[u][v] || firstPos[u]+1>lastPos[v] || lastPos[u]+1<firstPos[v]) w+=5.;
     w+=price*max(0LL,-reverseCost(job[u],job[v]))*invBudget;
   }
   cost(u,v)=w+noise*uniform()/n;
 }
 vector<int> owner(m,-1),next(m,-1),prev(m);
 vector<double> potential(m),distance(m);
 vector<char> done(m);
 vector<char> locked(m),forbidden(m*m);
 auto augment=[&](int startRow,double cutoff=1e70)->bool {
   fill(distance.begin(),distance.end(),1e80);
   fill(done.begin(),done.end(),0);
   int u=startRow,target=-1;
   double length=0;
   while (u!=-1) {
     double base=u==startRow?0:length-cost(u,next[u])+potential[next[u]];
     int v=-1;
     for (int j=0;j<m;++j) if (!done[j] && !locked[j]) {
       double d=base+cost(u,j)-potential[j];
       if (!forbidden[u*m+j] && d<distance[j]) {
         distance[j]=d;
         prev[j]=u;
       }
       if (v<0 || distance[j]<distance[v] || (distance[j]==distance[v] && owner[j]<0)) v=j;
     }
     if (v<0 || distance[v]>1e60 || distance[v]>cutoff+1e-12) return false;
     length=distance[v];
     done[v]=1;
     target=v;
     u=owner[v];
   }
   for (int j=0;j<m;++j) if (done[j]) potential[j]+=distance[j]-length;
   while (target>=0) {
     u=prev[target];
     owner[target]=u;
     swap(next[u],target);
   }
   return true;
 };
 for (int row=0;row<m;++row) {
   if ((row&15)==0 && elapsed()>=until) return {};
   if (!augment(row)) return {};
 }
 if (flat && price==0 && noise==0 && scale==quality+incumbent.edges.gain) {
   double internal=0;
   if (reduced) for (auto& path:pieces) for (int i=1;i<int(path.size());++i) {
     Link e=arc[path[i-1]][path[i]];
     internal+=RiskPrice*e.risk-e.gain/scale;
   }
   int explored=0;
   bool complete=true;
   double leafBound=-1e100;
   auto solve=[&](auto&& dfs,int depth)->void {
     if (elapsed()>=until || depth>40 || ++explored>40000) { complete=false; return; }
     double sum=internal;
     for (int i=0;i<m;++i) sum+=cost(i,next[i]);
     double upper=log(scale)-1.+quality/scale-sum-cheapest.bill*invBudget;
     if (upper<=incumbent.utility()+1e-12) return;
     vector<int> cycle;
     bitset<Max> seen;
     for (int i=0;i<m;++i) if (!seen[i]) {
       int size=0;
       vector<int> change;
       for (int u=i;!seen[u];u=next[u]) {
         seen.set(u);
         ++size;
         if (!locked[next[u]]) change.push_back(u);
       }
       if (size==m) {
         leafBound=max(leafBound,upper);
         retain(expand(next));
         return;
       }
       if (change.empty()) return;
       if (cycle.empty() || change.size()<cycle.size()) cycle=move(change);
     }
     auto oldNext=next,oldOwner=owner;
     auto oldPotential=potential;
     int fixed=0;
     for (int u:cycle) {
       if (elapsed()>=until || explored>40000) {complete=false;break;}
       int v=next[u];
       next[u]=owner[v]=-1;
       forbidden[u*m+v]=1;
       double cutoff=cost(u,v)-potential[v]+upper-incumbent.utility();
       if (augment(u,cutoff)) dfs(dfs,depth+1);
       forbidden[u*m+v]=0;
       next=oldNext;
       owner=oldOwner;
       potential=oldPotential;
       locked[v]=1;
       ++fixed;
     }
     for (int k=0;k<fixed;++k) locked[next[cycle[k]]]=0;
   };
   solve(solve,0);
   if (complete && !reduced && leafBound<=incumbent.utility()+1e-11)
     fixedOptimal=true;
 }
 struct Join {
   double loss;
   int a,b,c,d;
   bool operator<(const Join& x) const { return loss>x.loss; }
 };
 vector<int> label(m,-1);
 int components=0;
 for (int i=0;i<m;++i) if (label[i]<0) {
   for (int j=i;label[j]<0;j=next[j]) label[j]=components;
   ++components;
 }
 priority_queue<Join> heap;
 auto offer=[&](int u,int v) {
   if (label[u]==label[v]) return;
   int x=next[u],y=next[v];
   heap.push({cost(u,y)+cost(v,x)-cost(u,x)-cost(v,y),u,v,x,y});
 };
 if (components>1)
   for (int u=0;u<m;++u) for (int v=0;v<u;++v) offer(u,v);
 while (components>1) {
   if (elapsed()>=until || heap.empty()) return {};
   auto [loss,u,v,x,y]=heap.top();
   heap.pop();
   if (label[u]==label[v] || next[u]!=x || next[v]!=y) continue;
   int old=label[v];
   for (int& id:label) if (id==old) id=label[u];
   swap(next[u],next[v]);
   --components;
   for (int i=0;i<m;++i) { offer(u,i);offer(v,i); }
 }
 return expand(next);
}
void repairFragments(double until) {
 if (n<12) return;
 vector<double> rank(n);
 Order cuts(n-1);
 iota(cuts.begin(),cuts.end(),1);
 for (int iter=0;elapsed()<until;++iter) {
   double scale=max(1,quality+incumbent.edges.gain);
   int size=min(n-1,25+choose(min(n,120)));
   int center=choose(n),pivot=answer[center];
   auto edge=[&](int u,int v){return n*(arc[u][v].gain/scale-RiskPrice*arc[u][v].risk);};
   for (int i=1;i<n;++i) {
     int u=answer[i-1],v=answer[i];
     double z=uniform();
     switch (iter%4) {
       case 0: z+=3.*edge(u,v);break;
       case 1: z-=2.*max({edge(u,pivot),edge(pivot,u),edge(v,pivot),edge(pivot,v)});break;
       case 2: z+=edge(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
       default: break;
     }
     rank[i]=z;
   }
   if (size<n-1)
     nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return rank[a]<rank[b];});
   bitset<Max> split;
   for (int i=0;i<size;++i) split.set(cuts[i]);
   vector<Order> piece(1);
   for (int i=0;i<n;++i) {
     if (split[i]) piece.emplace_back();
     piece.back().push_back(answer[i]);
   }
   piece.push_back({n});
   retain(matching(scale,0.,0.,min(until,elapsed()+.014),piece));
 }
}
struct Node {
 Money tokens, suffix;
 int begin,end;
};
struct Edge {
 int u,to;
 Money extra;
 double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled() {
 return incumbent.bill<=budget && upperLog<=incumbent.utility()+1e-11;
}
// Prefix-state DAG. First push minimum suffix costs to the root,
// then search with nonnegative extra costs and a budget multiplier.
void solveNetwork(vector<Node>& graph,vector<Edge>& edges,double until,bool reverseTime=false,bool full=false) {
 auto submit=[&](const Order& order,Money=INF) {
   if (reverseTime) retain(Order(order.rbegin(),order.rend()));
   else retain(order);
 };
 int end=graph.size()-1;
 graph[end].suffix=0;
 for (int i=end-1;i>=0;--i) {
   Node& node=graph[i];
   int keep=node.begin;
   for (int j=node.begin;j<node.end;++j) {
     Edge x=edges[j];
     if (graph[x.to].suffix==INF) continue;
     x.extra+=graph[x.to].suffix;
     node.suffix=min(node.suffix,x.extra);
     edges[keep++]=x;
   }
   node.end=keep;
   for (int j=node.begin;j<node.end;++j) edges[j].extra-=node.suffix;
 }
 if (graph[0].suffix>=INF) return;
 const Money cap=budget-fixedBill-graph[0].suffix;
 Order path;
 path.reserve(n);
 for (int i=0;i!=end;) {
   int e=graph[i].begin;
   while (edges[e].extra) ++e;
   path.push_back(edges[e].u);
   i=edges[e].to;
 }
 submit(path,budget-cap);
 if (cap<0) return;
 vector<Money> spent(graph.size(),INF);
 spent[0]=0;
 int used=0;
 for (int i=0;i<end;++i) {
   auto& node=graph[i];
   int begin=node.begin;
   node.begin=used;
   if (spent[i]<=cap) for (int j=begin;j<node.end;++j) {
     Edge x=edges[j];
     Money cost=spent[i]+x.extra;
     if (cost>cap) continue;
     spent[x.to]=min(spent[x.to],cost);
     edges[used++]=x;
   }
   node.end=used;
 }
 edges.resize(used);
 double lambda=marginal,lo=1,hi=0;
 double lowGain=0,highGain=0;
 Money lowCost=-1,highCost=-1;
 double scale=max(1,quality+incumbent.edges.gain);
 auto reward=[&](int u,int v) {
   if(reverseTime) swap(u,v);
   return arc[u][v].gain/scale-RiskPrice*arc[u][v].risk;
 };
 double lambdaUsed=1;
 for (int pass=0;pass<17 && elapsed()<until;++pass) {
   for (int i=end-1;i>=0;--i) {
     if ((i&4095)==0 && elapsed()>=until) return;
     const auto& node=graph[i];
     for (int j=node.begin;j<node.end;++j) {
       Edge& x=edges[j];
       const auto& dest=graph[x.to];
       double best=x.to==end?0.:-1e80;
       for (int p=dest.begin;p<dest.end;++p)
         best=max(best,edges[p].value+reward(x.u,edges[p].u));
       x.value=best-lambda*invBudget*x.extra;
     }
   }
   lambdaUsed=lambda;
   int prevJob=n;
   Money demand=0;
   double gain=0;
   for (int i=0;i!=end;) {
     const Node& node=graph[i];
     int choice=node.begin;
     double best=-1e80;
     for (int p=node.begin;p<node.end;++p) {
       double d=edges[p].value+reward(prevJob,edges[p].u);
       if (d>best) {best=d;choice=p;}
     }
     const auto& x=edges[choice];
     demand+=x.extra;
     gain+=reward(prevJob,x.u);
     prevJob=x.u;
     i=x.to;
   }
   Money left=cap;
   path.clear();
   int last=n;
   for (int i=0;i!=end;) {
     const Node& node=graph[i];
     int choice=-1;
     double best=-1e80;
     for (int p=node.begin;p<node.end;++p) {
       double d=edges[p].value+reward(last,edges[p].u);
       if (d>best && edges[p].extra<=left) {
         best=d;
         choice=p;
       }
     }
     auto& x=edges[choice];
     path.push_back(x.u);
     left-=x.extra;
     last=x.u;
     i=x.to;
   }
   submit(path,budget-left);
   if (full) {
     double bound=log(scale)-1.+quality/scale+gain
            +invBudget*(double(cap)-budget-lambda*demand+(lambda-1)*cap);
     upperLog=min(upperLog,bound);
     if (settled()) return;
     if (demand<=cap && (lambda==1 || demand==cap) &&
       scale!=max(1,quality+incumbent.edges.gain) && pass<4) {
       scale=max(1,quality+incumbent.edges.gain);
       lambda=lo=1;hi=0;
       lowCost=highCost=-1;
       continue;
     }
   }
   if (demand>cap) {
     lo=lambda; lowGain=gain; lowCost=demand;
   } else {
     hi=lambda; highGain=gain; highCost=demand;
     if (lambda==1 || demand==cap) break;
   }
   if (!hi) lambda=lo*8;
   else if (lowCost<0) lambda=max(1.,hi/4);
   else {
     lambda=(lowGain-highGain)*budget/(lowCost-highCost);
     if (hi<=lo*1.000001 || lambda<=lo*(1.+1e-9) || lambda>=hi*(1.-1e-9)) break;
   }
 }
 lambda=marginal=lambdaUsed;
 if (lambda<=1 || elapsed()>=until || cap==0 || scale<=1) return;
 const double offset=log(scale)-1.+quality/scale-(budget-cap)*invBudget;
 double target=incumbent.utility()-offset;
 struct Label { double reward; Money money; int next; };
 vector<int> first(edges.size(),-1);
 vector<Label> labels;
 labels.reserve(65536);
 path.clear();
 int calls=0;
 bool stop=false;
 auto explore=[&](auto&& go,int node,int prev,Money cash,double score)->void {
   if ((++calls&2047)==0 && (elapsed()>=until || calls>=350000)) {
     stop=true;
     return;
   }
   if (node==end) {
     if (score>target+1e-12) {
       submit(path);
       target=incumbent.utility()-offset;
     }
     return;
   }
   pair<double,int> choices[64];
   int count=0;
   for (int p=graph[node].begin;p<graph[node].end;++p) {
     const Edge& x=edges[p];
     if (x.extra>cash) continue;
     double value=reward(prev,x.u)+x.value;
     if (score+value+(lambda-1)*cash*invBudget<=target+1e-12) continue;
     if (count==64) break;
     int j=count++;
     while (j && choices[j-1].first<value) {
       choices[j]=choices[j-1];
       --j;
     }
     choices[j]={value,p};
   }
   for (int k=0;k<count && !stop;++k) {
     int p=choices[k].second;
     const Edge& x=edges[p];
     Money rest=cash-x.extra;
     double updated=score+reward(prev,x.u)-x.extra*invBudget;
     bool dominated=false;
     int *link=&first[p],seen=0;
     while (*link>=0 && seen++<32) {
       Label& z=labels[*link];
       if (z.money>=rest && z.reward>=updated) {dominated=true;break;}
       if (z.money<=rest && z.reward<=updated) *link=z.next;
       else link=&z.next;
     }
     if (dominated) continue;
     labels.push_back({updated,rest,first[p]});
     first[p]=int(labels.size())-1;
     path.push_back(x.u);
     go(go,x.to,x.u,rest,updated);
     path.pop_back();
   }
 };
 explore(explore,0,n,cap,0.);
}
void exactLayers(double until) {
 using Set=bitset<Max>;
 if (unrestricted && n>16) return;
 int peak=0;
 for (int k=0;k<n;++k) {
   int width=0;
   for (int u=0;u<n;++u) width+=firstPos[u]<=k && lastPos[u]>=k;
   peak=max(peak,width);
 }
 if (peak>32 && n>20) {
   Order parent=cover();
   if (count(parent.begin(),parent.end(),-1)>4) return;
 }
 struct Prefix { Set used; uint64_t key; };
 uint64_t hashes[Max];
 uint64_t seed=913187;
 for (int u=0;u<n;++u) {
   seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;
   hashes[u]=seed;
 }
 vector<Prefix> layer(1),fresh;
 vector<Node> graph(1,{0,INF,0,0});
 vector<Edge> edges;
 vector<int> table(65536,-1),stamp(65536,-1);
 int base=0;
 for (int k=0;k<n;++k) {
   Order available;
   int due=0;
   for (int u=0;u<n;++u) if (firstPos[u]<=k && lastPos[u]>=k) {
     available.push_back(u);
     if (lastPos[u]==k) ++due;
   }
   sort(available.begin(),available.end(),[](int a,int b){return lastPos[a]<lastPos[b];});
   fresh.clear();
   int startNext=graph.size();
   for (const auto& p:layer) {
     if ((base&255)==0 && (elapsed()>until || edges.size()>680000 || graph.size()>240000)) return;
     graph[base].begin=int(edges.size());
     int forced=-1;
     for (int j=0;j<due;++j) if (!p.used[available[j]]) {
       if (forced>=0) { forced=-2;break; }
       forced=available[j];
     }
     int branches=0;
     if (forced!=-2) for (int u:available) {
       if (forced>=0 && lastPos[u]>k) break;
       if (p.used[u] || (ancestors[u]&~p.used).any()) continue;
       if (++branches>30) return;
       Set add=p.used;
       add.set(u);
       uint64_t key=p.key^hashes[u];
       int h=key&65535;
       while (stamp[h]==k && fresh[table[h]].used!=add) h=(h+1)&65535;
       if (stamp[h]!=k) {
         if (fresh.size()>=25000) return;
         stamp[h]=k;
         table[h]=int(fresh.size());
         fresh.push_back({add,key});
         graph.push_back({graph[base].tokens+job[u].tokens,INF,0,0});
       }
       edges.push_back({u,startNext+table[h],graph[base].tokens*job[u].price,0});
     }
     graph[base].end=int(edges.size());
     ++base;
   }
   if (fresh.empty()) return;
   layer.swap(fresh);
 }
 if (elapsed()<until && layer.size()==1) solveNetwork(graph,edges,until,false,true);
}
// Exchange [start,leftEnd) and [rightStart,end) without reversing either.
// When leftEnd == rightStart this is a rotation.
struct Move {
 int start, leftEnd, rightStart, end;
};
struct Route {
 Order seq;
 int pos[Max];
 Load prefix[Max];
 Result value;
 double penalty=0;
 Money ceiling;
 explicit Route(Order order):seq(move(order)),value(evaluate(seq)),ceiling(budget) {
   rebuild(0,n);
 }
 void rebuild(int l,int r) {
   for (int k=l;k<r;++k) {
     int u=seq[k];
     pos[u]=k;
     prefix[k+1]=prefix[k]+job[u];
   }
 }
 int at(int i) const { return i>=0 && i<n?seq[i]:n; }
 bool legal(Move m) const {
   if (unrestricted) return true;
   auto [a,b,c,d]=m;
   for (int i=a;i<b;++i) {
     int u=seq[i];
     if (i+d-b>lastPos[u]) return false;
     for (int v:after[u]) if (pos[v]>=b && pos[v]<d) return false;
   }
   for (int i=c;i<d;++i) {
     int u=seq[i];
     if (i-(c-a)<firstPos[u]) return false;
     for (int v:before[u]) if (pos[v]>=b && pos[v]<c) return false;
   }
   int shift=(d-c)-(b-a);
   if (shift>0) {
     for (int k=b;k<c;++k) if (k+shift>lastPos[seq[k]]) return false;
   } else if (shift<0) {
     for (int k=b;k<c;++k) if (k+shift<firstPos[seq[k]]) return false;
   }
   return true;
 }
 double test(Move m,double threshold,Result& trial,bool knownLegal=false) const {
   auto [a,b,c,d]=m;
   if (a<0 || d>n || a>=b || b>c || c>=d) return threshold;
   if (!unrestricted && (a+d-b>lastPos[seq[a]] || a<firstPos[seq[c]])) return threshold;
   Money delta=0;
   if (!flat) {
     Load left=prefix[b]-prefix[a],middle=prefix[c]-prefix[b],right=prefix[d]-prefix[c];
     delta=reverseCost(left,middle+right)+reverseCost(middle,right);
   }
   Money bill=value.bill+delta;
   if (bill>ceiling) return threshold;
   int head=at(a-1),tail=at(d),x=seq[a],y=seq[b-1],u=seq[c],v=seq[d-1];
   Link diff=arc[head][u]+arc[y][tail]-arc[head][x]-arc[v][tail];
   if (b==c) diff=diff+arc[v][x]-arc[y][u];
   else {
     int f=seq[b],l=seq[c-1];
     diff=diff+arc[v][f]+arc[l][x]-arc[y][f]-arc[l][u];
   }
   double charge=delta*invBudget+RiskPrice*diff.risk;
   if (bill>budget || value.bill>budget)
     charge+=penalty*invBudget*(max(0LL,bill-budget)-max(0LL,value.bill-budget));
   int base=quality+value.edges.gain;
   double gainChange=0;
   if (diff.gain) {
     if (base>0 && base+diff.gain>0) {
       double r=double(diff.gain)/base;
       if (r-charge<=threshold) return threshold;
       gainChange=log1p(r);
     } else gainChange=diff.gain>0?250.:-250.;
   }
   double deltaScore=gainChange-charge;
   if (deltaScore<=threshold || (!knownLegal && !legal(m))) return threshold;
   trial={bill,value.edges+diff};
   return deltaScore;
 }
 void apply(Move m,Result trial) {
   auto [a,b,c,d]=m;
   auto begin=seq.begin();
   if (b==c) rotate(begin+a,begin+b,begin+d);
   else if (b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
   else {
     rotate(begin+a,begin+c,begin+d);
     rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
   }
   rebuild(a,d);
   value=trial;
   if (value.beats(incumbent) || value.bill<cheapest.bill) retain(seq);
 }
 void descent(double until,int sweeps) {
   ceiling=max(budget,value.bill);
   penalty=value.bill>budget?1e9:0;
   Order anchors(n);
   iota(anchors.begin(),anchors.end(),0);
   const int lengths[]={1,2,3,1,4,6,8,2};
   for (int pass=0;pass<sweeps && elapsed()<until;++pass) {
     int len=lengths[pass%8];
     for (int k=n-1;k>0;--k) swap(anchors[k],anchors[choose(k+1)]);
     for (int i:anchors) {
       int end=i+len;
       if (end>n) continue;
       if ((i&15)==0 && elapsed()>=until) return;
       double threshold=1e-13;
       Result trial;
       Move best{};
       auto consider=[&](Move m) {
         Result updated;
         double d=test(m,threshold,updated);
         if (d>threshold) {
           threshold=d;
           best=m;
           trial=updated;
         }
       };
       int lo=firstPos[seq[i]], hi=lastPos[seq[end-1]]-len+1;
       for (int j=i-1;j>=lo;--j) {
         if (lastPos[seq[j]]<j+len) break;
         consider({j,i,i,end});
       }
       for (int j=i+1;j<=hi;++j) {
         if (firstPos[seq[j+len-1]]>j-1) break;
         consider({i,end,end,j+len});
       }
       if (len<=3) {
         for (int j=end+1;j<=hi;++j)
           if (firstPos[seq[j]]<=i) consider({i,end,j,j+len});
       }
       if (best.end) {
         apply(best,trial);
         ceiling=max(budget,value.bill);
       }
     }
   }
 }
};
vector<int> attractive[Max],incoming[Max];
void rankEdges() {
 double scale=max(1.,quality+88000.*(n-1));
 for (int u=0;u<n;++u) for (bool backward:{false,true}) {
   vector<pair<double,int>> ranks;
   for (int v=0;v<n;++v) if (u!=v) {
     int i=backward?v:u,j=backward?u:v;
     if (ancestors[i][j] || lastPos[i]+1<firstPos[j] || firstPos[i]+1>lastPos[j]) continue;
     ranks.emplace_back(RiskPrice*arc[i][j].risk-arc[i][j].gain/scale,v);
   }
   int count=min(24,int(ranks.size()));
   partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
   auto& list=backward?incoming[u]:attractive[u];
   for (int k=0;k<count;++k) list.push_back(ranks[k].second);
 }
}
Move propose(const Route& path) {
 int i=choose(n),j=0;
 unsigned kind=choose(16);
 if (kind<8) {
   int u=path.seq[i];
   bool rev=kind&1;
   const auto& wanted=rev?incoming[u]:attractive[u];
   if (wanted.empty()) return {};
   int rank=min(choose(wanted.size()),choose(wanted.size()));
   j=path.pos[wanted[rank]];
   if (rev) swap(i,j);
   if (j==i+1) return {};
   int len=1;
   if (kind>=2) len+=choose(kind>=6?min(33,n):7);
   if (choose(2)) {
     if (j>i) return {i+1,j,j,min(n,j+len)};
     return {j,min(i,j+len),min(i,j+len),i+1};
   }
   if (j>i) return {max(0,i+1-len),i+1,i+1,j};
   int split=max(j+1,i+1-len);
   return {j,split,split,i+1};
 }
 if (kind>=13) j=choose(n);
 else {
   int radius=min(n,kind<11?13:49);
   j=i+choose(2*radius+1)-radius;
   if (j<0 || j>=n) return {};
 }
 if (i==j) return {};
 if (i>j) swap(i,j);
 int span=j+1-i;
 if (kind==8 || kind==11 || kind==13) return {i,i+1,j,j+1};
 if (kind==9 || kind==12 || kind==14) {
   int left=1+choose(min(span/2,8));
   int right=choose(2)?left:1+choose(min(span-left,8));
   return {i,i+left,j+1-right,j+1};
 }
 int len=1+choose(min(span-1,12));
 int k=choose(2)?i+len:j+1-len;
 return {i,k,k,j+1};
}
void heatMove(Route& r,double temp) {
 int i=choose(n);
 int len=1;
 if (choose(3)) len+=choose(min(n-i,choose(3)?4:14));
 int e=i+len;
 const Order& seq=r.seq;
 int lo=0,hi=n-len;
 for (int j=i;j<e;++j) {
   int u=seq[j];
   lo=max(lo,firstPos[u]-(j-i));
   hi=min(hi,lastPos[u]-(j-i));
   for (int p:before[u]) if (r.pos[p]<i) lo=max(lo,r.pos[p]+1);
   for (int s:after[u]) if (r.pos[s]>=e) hi=min(hi,r.pos[s]-len);
 }
 if (lo==i && hi==i) return;
 const int x=seq[i],y=seq[e-1];
 const double slope=1./max(1,quality+r.value.edges.gain);
 auto edge=[&](int a,int b) {
   return arc[a][b].gain*slope-arc[a][b].risk*RiskPrice;
 };
 auto insert=[&](int a,int b) {
   return edge(a,x)+edge(y,b)-edge(a,b);
 };
 Load load=r.prefix[e]-r.prefix[i];
 double scores[Max];
 Money spare=r.ceiling-r.value.bill;
 scores[i]=insert(r.at(i-1),r.at(e));
 double best=scores[i];
 for (int j=i-1;j>=lo;--j) {
   int u=seq[j];
   if (lastPos[u]<j+len) {lo=j+1;break;}
   Money cost=reverseCost(r.prefix[i]-r.prefix[j],load);
   scores[j]=cost<=spare?insert(r.at(j-1),u)-cost*invBudget:-1e80;
   best=max(best,scores[j]);
 }
 for (int j=i+1;j<=hi;++j) {
   int u=seq[j+len-1];
   if (firstPos[u]>j-1) {hi=j-1;break;}
   Money cost=reverseCost(load,r.prefix[j+len]-r.prefix[e]);
   scores[j]=cost<=spare?insert(u,r.at(j+len))-cost*invBudget:-1e80;
   best=max(best,scores[j]);
 }
 if (lo==hi) return;
 double sum=0;
 for (int j=lo;j<=hi;++j) {
   if (scores[j]+9*temp>best) sum+=exp((scores[j]-best)/temp);
   scores[j]=sum;
 }
 int j=lower_bound(scores+lo,scores+hi+1,uniform()*sum)-scores;
 if (j==i || j>hi) return;
 Move m=j<i?Move{j,i,i,e}:Move{i,e,e,j+len};
 Result trial;
 if (r.test(m,-1e50,trial,true)>-1e50) r.apply(m,trial);
}
void combine(Order a,Order b,bool backwards,double until) {
 if (a==b || elapsed()>=until) return;
 if (backwards) {reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
 int ia[Max],ib[Max];
 for (int i=0;i<n;++i) {ia[a[i]]=i;ib[b[i]]=i;}
 struct Pair { int x,y; };
 vector<Pair> layer(1,{0,0}),next;
 vector<Node> graph;
 vector<Edge> edges;
 graph.reserve(12*n);
 edges.reserve(20*n);
 graph.push_back({0,INF,0,0});
 int index[Max]={},at=0;
 for (int k=0;k<n;++k) {
   if ((k&15)==0 && elapsed()>=until) return;
   int offset=graph.size();
   next.clear();
   for (auto entry:layer) {
     int x=entry.x,y=entry.y;
     graph[at].begin=int(edges.size());
     auto extend=[&](int u) {
       int pos=backwards?n-1-k:k;
       if (pos<firstPos[u] || pos>lastPos[u]) return;
       int i=x,j=y;
       while (i<n && (a[i]==u || ib[a[i]]<y)) ++i;
       while (j<n && (b[j]==u || ia[b[j]]<x)) ++j;
       Load step=job[u];
       if (backwards) swap(step.tokens,step.price);
       if (index[i]<offset) {
         index[i]=int(graph.size());
         graph.push_back({graph[at].tokens+step.tokens,INF,0,0});
         next.push_back({i,j});
       }
       edges.push_back({u,index[i],graph[at].tokens*step.price,0});
     };
     extend(a[x]);
     if (a[x]!=b[y]) extend(b[y]);
     graph[at++].end=int(edges.size());
   }
   if (next.empty()) return;
   layer.swap(next);
 }
 solveNetwork(graph,edges,until,backwards);
}
void bridge(Route& r,double temp) {
 int k=choose(n),u=r.seq[k];
 bool backwards=choose(2);
 const auto& adj=backwards?incoming[u]:attractive[u];
 if (adj.empty()) return;
 int v=adj[min(choose(adj.size()),choose(adj.size()))],j=r.pos[v];
 if (backwards) swap(k,j);
 if (j==k+1) return;
 Move best{};
 Result pick;
 double limit=temp*log(uniform());
 auto offer=[&](Move m) {
   Result val;
   double d=r.test(m,limit,val);
   if (d>limit) {limit=d;best=m;pick=val;}
 };
 if (k<j) {
   int i=k+1;
   int maxLeft=min(j-i,lastPos[r.seq[i]]-i);
   if (firstPos[r.seq[j]]<=i && maxLeft>=1) {
     int a=min(8,j-i),b=min({8,n-j,maxLeft});
     for (int s=1;s<=b;++s) {
       if (firstPos[r.seq[j+s-1]]>i+s-1) break;
       for (int t=1;t<=a;++t) {
         if (j+s-t>lastPos[r.seq[i]]) continue;
         offer({i,i+t,j,j+s});
       }
     }
   }
   for (int h=1;h<=min(11,i);++h) offer({i-h,i,i,j});
 } else {
   for (int h=1;h<=min(14,(k-j+2)/2);++h) {
     offer({j,j+h,j+h,k+1});
     if (k+1-j!=2*h) offer({j,k+1-h,k+1-h,k+1});
   }
 }
 if (best.end) r.apply(best,pick);
}
void anneal(Route& route,double until,int phase) {
 double begin=elapsed();
 if (until<=begin) return;
 bool tight=!flat && cheapest.bill>=budget-budget/200;
 double heat=(phase%3==0?.15:phase%3==1?.075:.24)/n;
 if (flat && unrestricted) heat*=.48;
 if (!flat && unrestricted && !phase) heat=.094/n;
 if (!tight && !flat && phase) heat=(phase%3==1?.054:phase%3==2?.082:.117)/n;
 double nextJoin=.15;
 Order checkpoint=route.seq;
 route.ceiling=tight && phase%3!=0?budget+budget/500:budget;
 for (;;) {
   double t=(elapsed()-begin)/(until-begin);
   if (t>=1.) break;
   double temp=heat*exp((tight || flat?-4.35:phase?-1.55:-2.15)*t);
   if (t>nextJoin && !unrestricted && !tight) {
     Order leader=answer;
     combine(leader,route.seq,phase&1,min(until,elapsed()+.006));
     combine(checkpoint,route.seq,!(phase&1),min(until,elapsed()+.006));
     checkpoint=route.seq;
     nextJoin+=.16;
   }
   route.penalty=5+200*t*t*t;
   if (t>.83 && route.value.bill>budget) route=Route(answer);
   if (t>.83) route.ceiling=budget;
   if (!tight && !flat) {
     for(int k=0;k<100;++k) bridge(route,temp*.87);
     int moves=unrestricted?10:52;
     for (int k=0;k<moves;++k) heatMove(route,temp*.92);
   }
   for (int step=0,total=tight || flat?1024:448;step<total;++step) {
     Move move=propose(route);
     if (!move.end) continue;
     Result trial;
     double cutoff=temp*log(uniform());
     if (route.test(move,cutoff,trial)>cutoff) route.apply(move,trial);
   }
 }
}
Order frontier(Order ref,int radius,int width,bool reverseTime,double price,
        double balance,double until,bool optimize=false) {
 using Bits=uint64_t;
 if (elapsed()>=until || int(ref.size())!=n) return {};
 if (reverseTime) reverse(ref.begin(),ref.end());
 int loc[Max],release[Max],due[Max];
 for (int i=0;i<n;++i) {
   int u=ref[i];
   loc[u]=i;
   release[u]=max(i-radius,reverseTime?n-1-lastPos[u]:firstPos[u]);
   due[u]=min(i+radius,reverseTime?n-1-firstPos[u]:lastPos[u]);
 }
 double scale=max(1,quality+incumbent.edges.gain);
 auto worth=[&](int u,int v) {
   const Link& e=reverseTime?arc[v][u]:arc[u][v];
   return n*(e.gain/scale-RiskPrice*e.risk);
 };
 double row[Max]={},col[Max]={};
 for (int step=0;step<4 && balance>0;++step) {
   for (int a=0;a<=n;++a) {
     double first=-1e10,second=-1e10;
     int left=a==n?0:max(0,loc[a]-2*radius-1);
     int right=a==n?n:min(n,loc[a]+2*radius+2);
     for (int j=left;j<=right;++j) {
       int b=j==right?n:ref[j];
       if (a==b) continue;
       int u=(step&1)?b:a,v=(step&1)?a:b;
       if (u==n) { if (release[v]) continue; }
       else if (v==n) { if (due[u]<n-1) continue; }
       else if (release[u]+1>due[v] || due[u]+1<release[v] ||
            (reverseTime?ancestors[v][u]:ancestors[u][v])) continue;
       double z=worth(u,v)-((step&1)?row[u]:col[v]);
       if (z>first) {second=first;first=z;}
       else if (z>second) second=z;
     }
     if (first>-1e9) (step&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
   }
 }
 vector<double> reduced((n+1)*(n+1));
 for (int u=0;u<=n;++u) for (int v=0;v<=n;++v)
   reduced[u*(n+1)+v]=worth(u,v)-balance*(row[u]+col[v]);
 struct Trace {int u,prior;};
 struct End {double score;int u,prior;};
 struct Group {Bits mask;End best,other;};
 vector<Trace> history;
 history.reserve(2*width*n);
 vector<Group> current,next;
 const End empty{-1e80,n,-1};
 current.push_back({(Bits(1)<<radius)-1,{0,n,-1},empty});
 int size=1;
 while (size<width*(4*radius+8)) size*=2;
 vector<int> slot(size,-1),stamp(size,-1);
 vector<Bits> keys(size);
 next.reserve(width*(radius+2));
 vector<Node> graph;
 vector<Edge> edges;
 struct Proposal {int from,u,child;};
 vector<Proposal> list;
 vector<int> selected;
 int baseLayer=0;
 if (optimize) {
   graph.reserve(n*width+1);
   graph.push_back({0,INF,0,0});
   edges.reserve(min(650000,n*width*4));
   list.reserve(width*(radius+2));
   selected.resize(width*(radius+2)+1);
 }
 const double unit=(reverseTime?-1.:1.)*n*price*invBudget;
 for (int k=0;k<n;++k) {
   if ((k&3)==0 && elapsed()>=until) return {};
   int left=k-radius,right=min(n-1,k+radius);
   Bits need[64]={},deadline[64]={},released=0;
   Bits full=(Bits(1)<<(right-left+1))-1;
   for (int j=max(left,0);j<=right;++j) {
     int u=ref[j],p=j-left;
     if (release[u]<=k) released|=Bits(1)<<p;
     deadline[max(0,due[u]-k)]|=Bits(1)<<p;
     for (int a:(reverseTime?after[u]:before[u]))
       if (loc[a]>=left) need[p]|=Bits(1)<<(loc[a]-left);
   }
   for (int d=1;d<=radius;++d) deadline[d]|=deadline[d-1];
   next.clear();
   list.clear();
   for (const Group& g:current) {
     Bits remaining=full&~g.mask;
     Bits allowed=remaining&released;
     if (!(g.mask&1)) allowed&=1;
     for (int d=0;d<radius && allowed;++d) {
       Bits pending=remaining&deadline[d];
       if (__builtin_popcountll(pending)>=d+1) {allowed&=pending;break;}
     }
     if (!allowed) continue;
     const double* a=&reduced[g.best.u*(n+1)];
     const double* b=&reduced[g.other.u*(n+1)];
     Load crossed;
     while (allowed) {
       int p=__builtin_ctzll(remaining);
       int u=ref[left+p];
       Bits bit=Bits(1)<<p;
       remaining^=bit;
       if (allowed&bit) {
         allowed^=bit;
         if (!(need[p]&~g.mask)) {
           double s=g.best.score+a[u],t=g.other.score+b[u];
           double value=max(s,t)-unit*reverseCost(crossed,job[u]);
           if (k==n-1) value+=reduced[u*(n+1)+n];
           End end{value,u,s>=t?g.best.prior:g.other.prior};
           Bits child=(g.mask|bit)>>1;
           int h=int((child*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
           while (stamp[h]==k && next[slot[h]].mask!=child) h=(h+1)&(size-1);
           if (stamp[h]!=k) {
             stamp[h]=k;
             keys[h]=child;
             slot[h]=int(next.size());
             next.push_back({child,end,empty});
           } else {
             auto& e=next[slot[h]];
             if (end.score>e.best.score) {e.other=e.best;e.best=end;}
             else if (end.score>e.other.score) e.other=end;
           }
           if (optimize) list.push_back({baseLayer+int(&g-current.data()),u,slot[h]});
         }
       }
       crossed=crossed+job[u];
     }
   }
   if (next.empty()) return {};
   if (int(next.size())>width) {
     nth_element(next.begin(),next.begin()+width,next.end(),
           [](const Group& a,const Group& b){return a.best.score>b.best.score;});
     if (optimize) {
       Bits reference=(Bits(1)<<radius)-1;
       for (int i=width;i<int(next.size());++i) if (next[i].mask==reference) {
         swap(next[i],next[width-1]);
         break;
       }
     }
     next.resize(width);
   }
   if (optimize) {
     int offset=graph.size();
     graph.resize(offset+next.size(),{0,INF,0,0});
     fill(selected.begin(),selected.end(),-1);
     for (int i=0;i<int(next.size());++i) {
       Bits key=next[i].mask;
       int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
       while (stamp[h]==k && keys[h]!=key) h=(h+1)&(size-1);
       if (stamp[h]!=k) return {};
       selected[slot[h]]=offset+i;
     }
     int it=0;
     for (int j=baseLayer;j<offset;++j) {
       Node& node=graph[j];
       node.begin=edges.size();
       for (;it<int(list.size()) && list[it].from==j;++it) {
         const auto& x=list[it];
         int to=selected[x.child];
         if (to<0) continue;
         int u=x.u;
         Load step=job[u];
         if (reverseTime) swap(step.tokens,step.price);
         graph[to].tokens=node.tokens+step.tokens;
         edges.push_back({u,to,node.tokens*step.price,0});
       }
       node.end=edges.size();
     }
     baseLayer=offset;
     if (edges.size()>850000) return {};
   }
   for (auto& g:next) {
     auto save=[&](End& e) {
       history.push_back({e.u,e.prior});
       e.prior=int(history.size())-1;
     };
     save(g.best);
     if (g.other.score>-1e75) save(g.other);
   }
   current.swap(next);
 }
 Order path;
 for (int i=current[0].best.prior;i>=0;i=history[i].prior) path.push_back(history[i].u);
 if (!reverseTime) reverse(path.begin(),path.end());
 retain(path);
 if (optimize && elapsed()<until) solveNetwork(graph,edges,until,reverseTime);
 return path;
}
void bandSearch(Order base,int w,double until) {
 if (elapsed()>=until || base.empty()) return;
 vector<Node> graph;
 vector<Edge> edges;
 graph.reserve(65536);
 edges.reserve(230000);
 graph.push_back({0,INF,0,0});
 vector<int> masks(1,(1<<w)-1),next;
 vector<int> lookup(1<<(2*w),-1);
 int where[Max],required[Max];
 for (int k=0;k<n;++k) where[base[k]]=k;
 int startLayer=0;
 for (int k=0;k<n;++k) {
   if ((k&7)==0 && elapsed()>=until) return;
   int left=k-w, right=min(k+w,n-1);
   for (int j=max(0,left);j<=right;++j) {
     int u=base[j];
     int mask=0;
     for (int p:before[u]) if (where[p]>=left) mask|=1<<(where[p]-left);
     required[j-left]=mask;
   }
   int nextLayer=graph.size();
   next.clear();
   unsigned allowed=0;
   for (int i=max(0,left);i<=right;++i) {
     int u=base[i];
     if (firstPos[u]<=k && k<=lastPos[u]) allowed|=1u<<(i-left);
   }
   for (int mask:masks) {
     int id=startLayer++;
     graph[id].begin=edges.size();
     Money tokens=graph[id].tokens;
     unsigned options=(mask&1)?allowed&~mask:allowed&1;
     for (;options;options&=options-1) {
       int j=__builtin_ctz(options);
       if (required[j]&~mask) continue;
       int u=base[left+j],child=(mask|(1<<j))>>1;
       if (w>5 && __builtin_popcount(unsigned(child)>>w)>(w==7?2:1)) continue;
       if (lookup[child]<nextLayer) {
         lookup[child]=graph.size();
         graph.push_back({tokens+job[u].tokens,INF,0,0});
         next.push_back(child);
       }
       edges.push_back({u,lookup[child],tokens*job[u].price,0});
     }
     graph[id].end=edges.size();
   }
   masks.swap(next);
   if (edges.size()>800000 || masks.empty()) return;
 }
 solveNetwork(graph,edges,until);
}
void remix(const Order& path,double until,int rounds) {
 Order line[2];
 int run=1+choose(6),side=0;
 for (int u:path) {
   if (!choose(run)) side^=1;
   line[side].push_back(u);
 }
 interleave(line[0],line[1],until,rounds);
}
void rescue(double until) {
 for (int k=0;k<90 && elapsed()<until && incumbent.bill>budget;++k) {
   bool back=k%2,unique;
   auto& graph=back?before:after;
   for (int u:topo) {
     auto& edges=graph[u];
     for (int i=int(edges.size())-1;i>0;--i) swap(edges[i],edges[choose(i+1)]);
   }
   Order path=contract(cover(back),back,unique);
   retain(path);
   if (incumbent.bill>budget) retain(schedule(path,back,0));
 }
 for (int it=0;incumbent.bill>budget && elapsed()<until;++it) {
   if (!backup.empty()) {
     Route work(backup);
     work.descent(min(until,elapsed()+.08),12);
     if (incumbent.bill>budget) bandSearch(backup,4,until);
     if (incumbent.bill>budget && elapsed()<until)
       frontier(backup,14+it%3*5,160,it%2,1e11,0.,min(until,elapsed()+.25),true);
     if (incumbent.bill<=budget) return;
     for (int t=0;t<4 && elapsed()<until;++t) remix(backup,until,0);
   }
   if (incumbent.bill<=budget) return;
   Order parent(n,-1);
   bool back=it%2,unique;
   for (int u:topo) {
     auto& options=back?after[u]:before[u];
     if (!options.empty()) parent[u]=options[choose(options.size())];
   }
   Order path=contract(parent,back,unique);
   retain(path);
   for (int dir=0;dir<2;++dir) {
     Order trial=schedule(path,dir,0);
     retain(trial);
     if (incumbent.bill<=budget) return;
     if (!trial.empty() && elapsed()<until) {
       Route repair(trial);
       repair.descent(min(until,elapsed()+.04),8);
     }
   }
 }
}
Order bundles(const Order& reference,double jitter,bool inverse) {
 struct Block {
   Order path;
   int release,due;
   double center;
   bitset<Max> in,prev,next;
 };
 vector<Block> blocks(n);
 int owner[Max],location[Max];
 for (int k=0;k<n;++k) {
   int u=reference[k];
   owner[u]=u;
   location[u]=k;
   auto& b=blocks[u];
   b.path={u};
   b.release=firstPos[u];b.due=lastPos[u];
   b.prev=ancestors[u]; b.next=descendants[u];b.in.set(u);
   b.center=k;
 }
 auto profit=[&](int u,int v) {
   return n*(arc[u][v].gain/max(1.,quality+88000.*(n-1))-arc[u][v].risk*RiskPrice);
 };
 vector<tuple<double,int,int>> bids;
 for (int u=0;u<n;++u) {
   const auto& out=attractive[u];
   for (int v:out) {
     const auto& in=incoming[v];
     if (in.empty()) continue;
     double score=profit(u,v);
     double row=out[0]==v && out.size()>1?profit(u,out[1]):profit(u,out[0]);
     double col=in[0]==u && in.size()>1?profit(in[1],v):profit(in[0],v);
     double diff=score-.5*(row+col);
     double weight=diff+.27*score+jitter*(uniform()-.5);
     weight-=.12*abs(location[u]-location[v])/n;
     if (weight>.034) bids.emplace_back(-weight,u,v);
   }
 }
 sort(bids.begin(),bids.end());
 for (auto [bid,u,v]:bids) {
   int a=owner[u],b=owner[v];
   if (a==b) continue;
   auto& x=blocks[a];auto& y=blocks[b];
   int len=x.path.size(),sz=len+y.path.size();
   if (sz>30 || x.path.back()!=u || y.path.front()!=v || (x.prev&y.in).any()) continue;
   auto all=x.in|y.in;
   auto pre=(x.prev|y.prev)&~all;
   auto post=(x.next|y.next)&~all;
   if ((pre&post).any()) continue;
   int lo=max({x.release,y.release-len,int(pre.count())});
   int hi=min({x.due,y.due-len,n-sz-int(post.count())});
   if (lo>hi) continue;
   for (int z:y.path) owner[z]=a;
   x.path.insert(x.path.end(),y.path.begin(),y.path.end());
   x.release=lo;x.due=hi;x.in=all;x.prev=pre;x.next=post;
   x.center+=y.center;
   y.path.clear();
 }
 vector<pair<double,int>> sorted;
 for (int a=0;a<n;++a) {
   auto& b=blocks[a];
   if (b.path.empty()) continue;
   double k=b.center/b.path.size();
   double place=.75*k+.25*(b.release+b.due+b.path.size()-1)*.5;
   sorted.emplace_back(place,a);
 }
 sort(sorted.begin(),sorted.end());
 Order hint;
 for (auto [t,a]:sorted) {
   auto& path=blocks[a].path;
   hint.insert(hint.end(),path.begin(),path.end());
 }
 return schedule(hint,inverse,0);
}
// Variable depth path of block exchanges. Carry a newly created weak
// connection to the next step; forbid undoing all prior exchanges.
// Keep a feasible incumbent while exploring a temporary sequence of losses.
// Cuts are gaps numbered 0 through n. The sentinels use node n.
// Candidate rankings affect exploration only. retain() recomputes exact scores.
void chase(double stop,double heat) {
 if(n<6||elapsed()>=stop)return;
 double begin=elapsed();
 int tries=0;
 static int ban[Max][Max];
 static int stamp=0;
 double denom=1./max(1,quality+incumbent.edges.gain);
 double out[Max]={},in[Max]={};
 auto w=[&](int u,int v){
  Link z=arc[u][v];return z.gain*denom-z.risk*RiskPrice;
 };
 for(int i=0;i<n;i++){
  if(!attractive[i].empty())out[i]=w(i,attractive[i][0]);
  if(!incoming[i].empty())in[i]=w(incoming[i][0],i);
 }
 auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
 int span=0; for(int i=0;i<n;i++)span+=lastPos[i]-firstPos[i];
 bool narrow=span<n*100;
 double scale=heat/n;
 int seen[Max]={},turn=0;
 Order current=answer;
 double prev=incumbent.utility();
 double drift=.028/n;
 while(elapsed()<stop){
 Route r(current);
 Order branch;
 double local=-1e90;
 double bestScore=incumbent.utility();
 ++tries;++stamp;
 int depth=5+choose(13);
 double credit=tries%5==0?.25:tries%5==1?.76:.56;
 double floorGap=(tries%3==0?.28:.43)/n;
 bool close=choose(2);
 double temperature=scale*(.3+uniform())*(1.25-.82*(elapsed()-begin)/(stop-begin));
 int cut=choose(n+1);
 for(int z=choose(8);z>0;--z){
   int k=1+choose(n-1);
   if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
 }
 r.ceiling=budget+budget/800;
 r.penalty=3;
 for(int t=0;t<depth && elapsed()<stop;t++){
   Move best{};
   Result trial;
   double high=-1e9,cutoff=-(t?.62:.48)/n;
   int next=-1;
   auto offer=[&](Move m){
     Result v;
     double gain=r.test(m,cutoff,v,true);
     if(gain<=cutoff)return;
     auto [a,b,c,d]=m;
     int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
     if(ban[l][u]==stamp || ban[y][q]==stamp)return;
     double weak=-1e8; int carry=-1;
     auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
     check(l,u,a);check(y,q,d);
     if(b==c){
       if(ban[z][x]==stamp)return;
       check(z,x,a+d-c);
     }else{
       if(ban[z][r.seq[b]]==stamp || ban[r.seq[c-1]][x]==stamp)return;
       check(z,r.seq[b],a+d-c);check(r.seq[c-1],x,a+d-b);
     }
     // Part of the weak edge loss can be recovered by the next move.
     double priority=gain+min(floorGap,weak)*credit+temperature*uniform();
     if(priority>high && r.legal(m)){
       high=priority;trial=v;best=m;next=carry;
       cutoff=max(cutoff,high-floorGap*credit-temperature);
     }
   };
   const int H=close?3:choose(3)?6:14;
   auto scan=[&](int i){
     if(i==cut||seen[i]==turn)return;
     seen[i]=turn;
     int a=min(cut,i),b=max(cut,i);
     const int head=r.at(a-1),tail=r.at(b);
     int x=r.seq[a],y=r.seq[b-1];
     if(b<n && a>=firstPos[tail]){
       int hi=min({n-b,H,lastPos[x]-a});
       for(int k=1;k<=hi;k++){
         if(firstPos[r.seq[b+k-1]]>a+k-1)break;
         offer({a,b,b,b+k});
       }
     }
     if(a && b-1<=lastPos[head]){
       int hi=min({a,H,a-firstPos[x]});
       for(int k=1;k<=hi;k++){
         if(lastPos[r.seq[a-k]]<b-k)break;
         offer({a-k,a,a,b});
       }
     }
     if(b-a>1){
       int hi=min(b-a-1,H);
       for(int k=1;k<=hi;k++){
         if(b-k>lastPos[x]||firstPos[r.seq[a+k]]>a)continue;
         offer({a,a+k,a+k,b});
       }
       hi=min(hi,b-a-1-hi);
       for(int k=1;k<=hi;k++){
         if(a+k-1<firstPos[y]||lastPos[r.seq[b-k-1]]<b-1)continue;
         offer({a,b-k,b-k,b});
       }
     }
     if(b<n && firstPos[tail]<=a && lastPos[x]>=b){
       offer({a,a+1,b,b+1});
       if(b-a>2 && b+1<n){
         offer({a,a+2,b,b+2});
         if(!close){offer({a,a+1,b,b+2});offer({a,a+2,b,b+1});}
       }
     }
   };
   ++turn;
   int rad=narrow?18:close?13:choose(3)?37:100;
   for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
   if(cut)for(int v:attractive[r.seq[cut-1]])scan(r.pos[v]);
   if(cut<n)for(int v:incoming[r.seq[cut]])scan(r.pos[v]+1);
   if(!best.end)break;
   for(int k:{best.start,best.leftEnd,best.rightStart,best.end})ban[r.at(k-1)][r.at(k)]=stamp;
   r.apply(best,trial);
   if(incumbent.utility()>bestScore+1e-12){break;}
   if(t>=1 && r.value.bill<=budget && r.value.utility()>local && r.value.utility()>prev-.20/n){
      local=r.value.utility();branch=r.seq;
   }
   if(r.value.utility()<bestScore-1./n)break;
   cut=next;
 }
 if(!unrestricted && tries%11==0)combine(answer,r.seq,choose(2),stop);
 if(incumbent.utility()>bestScore+1e-12 || (tries%37)==0){
   current=answer;prev=incumbent.utility();
 }else if(local>bestScore-.23/n && local>prev+drift*log(uniform())){
   current=move(branch);prev=local;
 }
 }
}
void search() {
 if (initialize()) {fixedOptimal=true;return;}
 const double hard=limit-.015;
 double endTime=min(hard,limit*.48);
 if (!unrestricted) exactLayers(min(hard*.2,elapsed()+.11));
 if (settled()) return;
 int range=0;for(int u=0;u<n;u++)range+=lastPos[u]-firstPos[u];
 if(range<=n*75 && !unrestricted)endTime=hard-.02;
 if (incumbent.bill>budget) rescue(hard);
 if (incumbent.bill>budget || elapsed()>=endTime) return;
 rankEdges();
 if (unrestricted) {
   retain(matching(max(1.,quality+91000.*(n-1)),0.,0.,endTime*.28));
   if (flat) {
     for (int t=0;t<3 && !fixedOptimal && elapsed()<endTime*.30;++t) {
       int denom=max(1,quality+incumbent.edges.gain);
       retain(matching(denom,0.,0.,min(endTime*.30,elapsed()+.29)));
       if (quality+incumbent.edges.gain==denom) break;
     }
   }
 }
 if (fixedOptimal) return;
 Route greedy(answer);
 greedy.descent(min(endTime,elapsed()+.14),16);
 if (flat && unrestricted) repairFragments(min(endTime,elapsed()+.65));
 int span=0;
 for (int u=0;u<n;++u) span+=lastPos[u]-firstPos[u];
 bool local=!unrestricted && span<75*n;
 Order otherParent=backup;
 if (!unrestricted && cheapest.bill<budget-budget/200) {
   for (int step=0;step<4 && elapsed()<endTime*.13;++step) {
     Order path=bundles(step<2?backup:answer,.02+step*.019,step%2);
     if (evaluate(path).bill>budget) continue;
     Route seed(path);
     retain(path);
     seed.descent(min(endTime,elapsed()+.023),5);
     combine(answer,seed.seq,step%2,min(endTime,elapsed()+.012));
   }
 }
 double recent=incumbent.utility();
 int stale=0;
 for (int phase=0;elapsed()<endTime;++phase) {
   if (incumbent.utility()>recent+1e-8) {recent=incumbent.utility();stale=0;}
   else ++stale;
   if (stale>=5 && elapsed()>.94 && (n<=68 || span<=9*n)) break;
   bool tight=!flat && cheapest.bill>=budget-budget/200;
   if (local && !tight && elapsed()<endTime) {
     int w=phase%3==0?15:phase%3==1?10:22;
     int breadth=min(phase%3==0?620:470,148000/n);
     Order seed=frontier(answer,w,breadth,phase%2,phase%3==1?.72:1.,phase%3==1?.2:.78,
               min(endTime,elapsed()+.50),true);
     if (evaluate(seed).bill<=budget) {
       Route tune(seed);
       tune.descent(min(endTime,elapsed()+.03),5);
     }
   }
   if (!unrestricted && elapsed()<endTime) {
     int w=tight?5:(phase%3==0?4:phase%3==1?7:9);
     bandSearch(answer,w,min(endTime,elapsed()+(tight?.25:.12)));
   }
   if (tight && !unrestricted && elapsed()<endTime) {
     int radius=phase%3==0?14:phase%3==1?21:10;
     int width=min(520,106000/n);
     frontier(phase%3==0?backup:answer,radius,width,phase%2,
          max(1.,marginal*(phase%2?.90:1.04)),phase%3==0?.0:.35,
          min(endTime,elapsed()+.49),true);
   }
   if (phase && !unrestricted) {
     double until=min(endTime,elapsed()+.035);
     for (int k=0;k<3 && elapsed()<until;++k) remix(answer,until,tight?10:2);
   }
   if (flat && unrestricted && phase) repairFragments(min(endTime,elapsed()+.15));
   Order old=answer;
   Order path=answer;
   if (phase%4==2 && (tight || unrestricted || phase>4)) {
     Order other=(!tight && !unrestricted)?
       bundles(backup,.1,choose(2)):schedule(backup,choose(2),.6+uniform()*2.);
     Result v=evaluate(other);
     if (v.bill<=budget) {
       retain(other);
       path=move(other);
     } else if (tight) path=backup;
   }
   if (phase && unrestricted && phase%3==1) {
     Order other=matching(max(1,quality+incumbent.edges.gain),flat?0.:5.,.02*uniform(),min(endTime,elapsed()+.12));
     if (evaluate(other).bill<=budget) {
       retain(other);
       path=move(other);
     }
   }
   Route work(move(path));
   double slice=clamp(.05+n*.0018,.15,1.0);
   if (!flat && !tight) slice*=.62;
   if (tight) slice*=.83;
   if (tight && !unrestricted) slice*=.45;
   if (local && !tight) slice*=.68;
   double reserve=unrestricted?0.:.10;
   anneal(work,min(endTime-reserve,elapsed()+slice),phase);
   if (!unrestricted && elapsed()<endTime) {
     double until=min(endTime,elapsed()+.050);
     combine(answer,work.seq,phase&1,until);
     combine(answer,otherParent,!(phase&1),until);
     combine(answer,old,phase&1,until);
     otherParent=work.seq;
   }
   if (elapsed()>=endTime-reserve-.001 && reserve>0) {
     bandSearch(answer,4,endTime);
     break;
   }
   Route polish(answer);
   polish.descent(min(endTime,elapsed()+.06),8);
 }
}
}
int main(){
 using namespace routing;
 if(!readProblem())return 0;
 search();
 if(!fixedOptimal&&!settled()&&incumbent.bill<=budget)chase(limit-.016,.107);
 if(answer.empty())answer=topo;
 for(int i=0;i<n;i++)printf("%d%c",answer[i]+1,i+1==n?'\n':' ');
}
