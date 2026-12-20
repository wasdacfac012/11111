// Exact extendability of simultaneous mandatory adjacencies on ordered anchors.
// A route may use all remaining tasks in any order compatible with the DAG and windows.
// This checks structural feasibility. It does not check the original nonlinear budget.
#include <bits/stdc++.h>
using namespace std;
using V=vector<int>;
struct Jobs{V lo,hi;vector<pair<int,int>> dag;};
struct Anchors{
 int n,m;
 V H,id,lo,hi,p,q,other,rank,top;
 bool acyclic=true;
 long long scans=0;
 vector<vector<V>> forced;
 V first;
 Anchors(const Jobs &j,V order):n(j.lo.size()),m(order.size()),H(move(order)),id(n,-1),
      lo(j.lo),hi(j.hi),p(n,-1),q(n,m){
    assert(m>=1 && m<=n);
    vector<V> out(n);
    V deg(n);rank.resize(n);
    for(auto [x,y]:j.dag)out[x].push_back(y),deg[y]++;
    for(int i=0;i<m;i++){
       int x=H[i];assert(0<=x&&x<n&&id[x]==-1);id[x]=p[x]=q[x]=i;
       if(i)out[H[i-1]].push_back(x),deg[x]++;
    }
    for(int i=0;i<n;i++){if(!deg[i])top.push_back(i);if(id[i]<0)other.push_back(i);}
    for(int z=0;z<int(top.size());z++){
       int x=top[z];
       for(int y:out[x]){
          p[y]=max(p[y],p[x]);lo[y]=max(lo[y],lo[x]+1);
          if(!--deg[y])top.push_back(y);
       }
    }
    if(int(top.size())!=n){acyclic=false;return;}
    for(int k=n-1;k>=0;k--){
       int x=top[k];rank[x]=k;
       for(int y:out[x])q[x]=min(q[x],q[y]),hi[x]=min(hi[x],hi[y]-1);
       if(lo[x]>hi[x]){acyclic=false;return;}
    }
    first=earliest(V(m));
 }
 // Given componentwise lower limits t, return the least structurally feasible
 // vector >=t, or empty if none. An optional witness contains every free job.
 V earliest(V t,V* witness=nullptr){
    if(!acyclic)return {};
    V a(n),b(n),head(n),link(n),at(n),cnt(n);
    using Pair=pair<int,int>;
    while(true){
       scans++;
       for(int i=0;i<m;i++){
          t[i]=max(t[i],max(lo[H[i]],i?t[i-1]+1:0));
          if(t[i]>hi[H[i]])return {};
       }
       fill(at.begin(),at.end(),-1);fill(head.begin(),head.end(),-1);
       for(int i=0;i<m;i++)at[t[i]]=H[i];
       bool retry=false;
       for(int x:other){
          a[x]=max(lo[x],p[x]<0?0:t[p[x]]+1);
          b[x]=min(hi[x],q[x]==m?n-1:t[q[x]]-1);
          if(a[x]>b[x]){
             if(a[x]>hi[x]||q[x]==m)return {};
             t[q[x]]=a[x]+1;retry=true;break;
          }
          link[x]=head[a[x]];head[a[x]]=x;
       }
       if(retry)continue;
       priority_queue<Pair,vector<Pair>,greater<Pair>> tasks;
       for(int z=0;z<n;z++){
          for(int x=head[z];x>=0;x=link[x])tasks.emplace(b[x],rank[x]);
          if(at[z]<0&&!tasks.empty()){at[z]=top[tasks.top().second];tasks.pop();}
          if(!tasks.empty()&&tasks.top().first<=z){
             // All jobs due by z with release >=s need unblocked slots [s,z].
             fill(cnt.begin(),cnt.end(),0);
             for(int x:other)if(b[x]<=z)cnt[a[x]]++;
             int s=z,excess=0;
             for(;s>=0;s--){
                excess+=cnt[s]-(at[s]<0||id[at[s]]<0);
                if(excess>0)break;
             }
             assert(s>=0);
             int k=int(upper_bound(t.begin(),t.end(),z+1)-t.begin())-1;
             if(k<0)return {};
             // Only the last anchor at or before z+1 can release this overload.
             t[k]=max(t[k]+1,z+1);retry=true;break;
          }
       }
       if(retry)continue;
       if(witness)*witness=at;
       return t;
    }
 }
 void build(){
    if(first.empty())return;
    forced.assign(m,vector<V>(n+1));
    for(int i=0;i<m;i++){
       V u=first;
       for(int a=first[i];a<n;){
          for(;a<=u[i];a++)forced[i][a]=u;
          if(a==n)break;
          u[i]=a;u=earliest(u);
          if(u.empty())break;
       }
    }
 }
 // locks[i] requires H[i] immediately before H[i+1]; all locks apply together.
 V query(const V &locks,V* witness=nullptr){
    if(first.empty())return {};
    V t=first;
    bool again=true;
    while(again){
       again=false;
       for(int i=m-2;i>=0;i--)if(locks[i]&&t[i+1]>t[i]+1){
          const V &u=forced[i][t[i+1]-1];if(u.empty())return {};
          for(int h=0;h<m;h++)t[h]=max(t[h],u[h]);
          again=true;
       }
    }
    if(witness){
       V result=earliest(t,witness);assert(result==t);
    }
    return t;
 }
};
// Exact unrestricted structural check for a single (small) lock set.
// Enumerate only relative orders of locked paths, not those of the free tasks.
V extend_unordered(const Jobs &j,const vector<pair<int,int>>& locks){
 int n=j.lo.size();
 V left(n,-1),right(n,-1),block(n,-1),offset(n);
 for(auto [x,y]:locks){
    if(x==y||(right[x]>=0&&right[x]!=y)||(left[y]>=0&&left[y]!=x))return {};
    right[x]=y;left[y]=x;
 }
 vector<V> path;
 for(int i=0;i<n;i++)if(left[i]<0&&right[i]>=0){
    int id=path.size();path.emplace_back();
    for(int x=i;x>=0;x=right[x]){
       block[x]=id;offset[x]=path.back().size();path.back().push_back(x);
    }
 }
 int k=path.size();
 for(int i=0;i<n;i++)if(block[i]<0){
    if(left[i]>=0||right[i]>=0)return {};
    block[i]=path.size();path.push_back({i});
 }
 int z=path.size();vector<V> out(z);V deg(z),top;
 for(auto [x,y]:j.dag){
    int u=block[x],v=block[y];
    if(u==v){if(offset[x]>=offset[y])return {};}
    else out[u].push_back(v),++deg[v];
 }
 vector<vector<char>> prev(z,vector<char>(k));
 for(int i=0;i<z;i++)if(!deg[i])top.push_back(i);
 for(int i=0;i<int(top.size());i++){
    int x=top[i];
    for(int y:out[x]){
       for(int a=0;a<k;a++)prev[y][a]|=prev[x][a];
       if(x<k)prev[y][x]=1;
       if(!--deg[y])top.push_back(y);
    }
 }
 if(int(top.size())!=z)return {};
 V ans;
 if(!k){Anchors a(j,{0});a.earliest(V(1),&ans);return ans;}
 V order,used(k);
 auto dfs=[&](auto &&self)->bool{
   if(int(order.size())==k){
      V H,adj;
      for(int u:order)for(int x:path[u]){
          if(!H.empty())adj.push_back(right[H.back()]==x);
          H.push_back(x);
      }
      Anchors a(j,H);
      if(a.first.empty())return false;
      // Single query, no threshold precomputation. Raise all active gap bounds.
      V t=a.first;
      while(true){
         bool changed=false;
         for(int i=int(adj.size())-1;i>=0;i--)if(adj[i]&&t[i]+1<t[i+1]){
            t[i]=t[i+1]-1;changed=true;
         }
         if(!changed){a.earliest(t,&ans);return true;}
         t=a.earliest(t);if(t.empty())return false;
      }
   }
   for(int u=0;u<k;u++)if(!used[u]){
      bool ok=true;
      for(int a=0;a<k;a++)if(prev[u][a]&&!used[a]){ok=false;break;}
      if(!ok)continue;
      used[u]=1;order.push_back(u);
      if(self(self))return true;
      order.pop_back();used[u]=0;
   }
   return false;
 };
 dfs(dfs);return ans;
}

#ifdef ANCHOR_TEST
bool valid(const Jobs&j,const V& p){
    int n=p.size();V pos(n,-1);
    for(int i=0;i<n;i++){
       int x=p[i];if(x<0||x>=n||pos[x]>=0||i<j.lo[x]||i>j.hi[x])return false;
       pos[x]=i;
    }
    for(auto [x,y]:j.dag)if(pos[x]>=pos[y])return false;
    return true;
}
int main(){
 mt19937 rng(719120);
 mt19937 alt(9650);int freeq=0,freeyes=0;
 long long perm=0,hits=0,queries=0,truths=0,hard=0,scans=0,basis=0;
 for(int it=0;it<500;it++){
    int n=5+rng()%4,m=2+rng()%(n-1);
    Jobs j{V(n),V(n,n-1),{}};
    V ord(n);iota(ord.begin(),ord.end(),0);shuffle(ord.begin(),ord.end(),rng);
    for(int i=0;i<n;i++){
       int x=ord[i];
       if(it%4!=0){j.lo[x]=rng()%(i+1);j.hi[x]=i+rng()%(n-i);}
       for(int b=0;b<i;b++)if(int(rng()%100)<15+(it%3)*12)j.dag.emplace_back(ord[b],x);
    }
    V sel(n);iota(sel.begin(),sel.end(),0);shuffle(sel.begin(),sel.end(),rng);sel.resize(m);
    sort(sel.begin(),sel.end());for(int &x:sel)x=ord[x];
    if(it%5==2)shuffle(sel.begin(),sel.end(),rng);
    Anchors solver(j,sel);solver.build();
    const int M=1<<(m-1);vector<V> best(M),imp(m*n);
    vector<pair<int,int>> edges;
    for(int i=0;i<5;i++){
       int x=alt()%(n-1),y=(alt()%2?x+1:alt()%n);edges.emplace_back(ord[x],ord[y]);
    }
    bool exists[32]{};
    V path(n);iota(path.begin(),path.end(),0);
    auto improve=[m](V &a,const V&b){
       if(a.empty())a=b;
       else for(int i=0;i<m;i++)a[i]=min(a[i],b[i]);
    };
    do {
       perm++;if(!valid(j,path))continue;
       int yes=0;V pos(n);
       for(int i=0;i<n;i++)pos[path[i]]=i;
       for(int i=0;i<5;i++)if(pos[edges[i].first]+1==pos[edges[i].second])yes|=1<<i;
       for(int s=yes;;s=(s-1)&yes){exists[s]=true;if(!s)break;}
       V t;for(int x:sel)t.push_back(find(path.begin(),path.end(),x)-path.begin());
       if(!is_sorted(t.begin(),t.end()))continue;
       hits++;
       for(int i=0;i<m;i++)for(int a=0;a<=t[i];a++)improve(imp[i*n+a],t);
       int mask=0;for(int i=0;i+1<m;i++)if(t[i+1]==t[i]+1)mask|=1<<i;
       for(int s=mask;;s=(s-1)&mask){improve(best[s],t);if(!s)break;}
    }while(next_permutation(path.begin(),path.end()));
    if(!solver.first.empty())for(int i=0;i<m;i++)for(int a=solver.first[i];a<n;a++){
       assert(solver.forced[i][a]==imp[i*n+a]);basis++;
    }
    for(int mask=0;mask<M;mask++){
       V w,locks(m-1);
       for(int i=0;i+1<m;i++)locks[i]=mask>>i&1;
       V t=solver.query(locks,&w);queries++;
       assert(t==best[mask]);
       if(!t.empty()){
          assert(valid(j,w));truths++;
          for(int i=0;i<m;i++)assert(w[t[i]]==sel[i]);
          for(int i=0;i+1<m;i++)if(locks[i])assert(t[i]+1==t[i+1]);
       }else if(__builtin_popcount(mask)>=3){
          bool ok=true;
          for(int i=0;i+1<m;i++)if(locks[i])for(int k=i+1;k+1<m;k++)
             if(locks[k]&&best[(1<<i)|(1<<k)].empty())ok=false;
          hard+=ok;
       }
    }
    for(int mask=0;mask<32;mask++){
       vector<pair<int,int>> lock;
       for(int i=0;i<5;i++)if(mask>>i&1)lock.push_back(edges[i]);
       V w=extend_unordered(j,lock);freeq++;freeyes+=!w.empty();
       assert(!w.empty()==exists[mask]);
       if(!w.empty()){
           assert(valid(j,w));V pos(n);
           for(int i=0;i<n;i++)pos[w[i]]=i;
           for(auto [x,y]:lock)assert(pos[x]+1==pos[y]);
       }
    }
    scans+=solver.scans;
 }
 cout<<"tiny instances=500 perms="<<perm<<" ordered_feasible="<<hits<<" thresholds="<<basis
     <<" queries="<<queries<<" feasible="<<truths<<" infeasible_with_all_pairs="<<hard<<" scans="<<scans<<"\n";
 cout<<"unordered="<<freeq<<" feasible="<<freeyes<<"\n";
 // Illustrative throughput only. A hidden feasible baseline defines DAG and windows.
 int n=500,m=16;Jobs j{V(n),V(n,n-1),{}};
 for(int i=0;i<n;i++){
   j.lo[i]=max(0,i-int(rng()%121));j.hi[i]=min(n-1,i+int(rng()%121));
   if(i>=12)j.dag.emplace_back(i-12,i);
 }
 V sel;
 for(int i=0;i<m;i++)sel.push_back(25+i*30);
 auto tm=[](){return double(clock())/CLOCKS_PER_SEC;};
 double a=tm();Anchors p(j,sel);p.build();double b=tm();
 int ct=0;
 for(int mask=0;mask<(1<<(m-1));mask++){
    V locks(m-1);
    for(int i=0;i+1<m;i++)locks[i]=mask>>i&1;
    ct+=!p.query(locks).empty();
 }
 cout<<fixed<<setprecision(6)<<"large n="<<n<<" anchors="<<m<<" scans="<<p.scans<<" feasible="<<ct
     <<" total="<<(1<<(m-1))<<" prep_cpu="<<b-a<<" batch_cpu="<<tm()-b<<"\n";
}
#endif
