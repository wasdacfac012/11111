// Independent balanced-cut recursive constructor with endpoint DP, C++17.
// g++ -std=c++17 -O3 -march=native AstraPartition.cpp -o partition
// ./partition 3.95 15076213 < input
// Optionally pass a valid route as argv[3] for a distinct in-process warm experiment.
#include <bits/stdc++.h>
using namespace std;using I=long long;using Path=vector<int>;const int N=505;const I INF=3000000000000000000LL;const double DNEG=-1e99;
int n,Q,O[N],P[N],L[N],H[N],G[N][N],R[N][N];I B,C0;vector<int>pre[N],post[N],top;bitset<N>anc[N],desc[N];
I regret[N][N],affinity[N][N],caps[N][N];int mate[N];vector<int>smith;I PSO[N],PSP[N];int smithPos[N];double tangent,eta=1;
using Clock=chrono::steady_clock;auto start=Clock::now();double sec(){return chrono::duration<double>(Clock::now()-start).count();}double endtime=3.9;mt19937_64 rng(15076213);
struct Val{I c=0,g=0,r=0;};double util(Val v){return Q+v.g>0?log(double(Q+v.g))-double(v.c)/B-double(v.r)/500000.:-1e90;}
Val eval(const Path&p){Val v{C0,0,0};I s=0;for(int t=0;t<n;t++){int j=p[t];v.c+=s*P[j];s+=O[j];if(t)v.g+=G[p[t-1]][j],v.r+=R[p[t-1]][j];}return v;}
bool better(Val a,Val b){if(a.c>B||b.c>B){if(a.c!=b.c)return a.c<b.c;}return util(a)>util(b)+1e-13;}
bool valid(const Path&p){if(int(p.size())!=n)return false;bitset<N>seen;for(int t=0;t<n;t++){int i=p[t];if(i<0||i>=n||seen[i]||t<L[i]||t>H[i]||(anc[i]&~seen).any())return false;seen[i]=1;}return true;}
void read(){I init;cin>>n>>init>>B;for(int i=0;i<n;i++){double q;int f;cin>>q>>O[i]>>P[i]>>f;Q+=llround(q*1000);C0+=init*P[i]+1LL*f*O[i];}for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x;cin>>x;G[i][j]=llround(x*1000);}for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x;cin>>x;R[i][j]=llround(x*1000);}int m,d[N]={};cin>>m;while(m--){int a,b;cin>>a>>b;--a;--b;pre[b].push_back(a);post[a].push_back(b);d[b]++;}for(int i=0;i<n;i++){cin>>L[i]>>H[i];L[i]--;H[i]--;if(!d[i])top.push_back(i);}for(int k=0;k<n;k++){int i=top[k];L[i]=max(L[i],int(anc[i].count()));for(int j:post[i]){L[j]=max(L[j],L[i]+1);anc[j]|=anc[i];anc[j][i]=1;if(!--d[j])top.push_back(j);}}for(int k=n-1;k>=0;k--){int i=top[k];H[i]=min(H[i],n-1-int(desc[i].count()));for(int j:pre[i]){H[j]=min(H[j],H[i]-1);desc[j]|=desc[i];desc[j][i]=1;}}}
vector<int> assignment(const vector<vector<double>>&a){int m=a.size();vector<double>u(m+1),v(m+1),dist(m+1);vector<int>p(m+1),way(m+1),res(m);vector<char>used(m+1);for(int i=1;i<=m;i++){p[0]=i;fill(dist.begin(),dist.end(),1e100);fill(used.begin(),used.end(),0);int j0=0;do{used[j0]=1;int i0=p[j0],j1=0;double delta=1e100;for(int j=1;j<=m;j++)if(!used[j]){double x=-a[i0-1][j-1]-u[i0]-v[j];if(x<dist[j])dist[j]=x,way[j]=j0;if(dist[j]<delta)delta=dist[j],j1=j;}for(int j=0;j<=m;j++){if(used[j])u[p[j]]+=delta,v[j]-=delta;else dist[j]-=delta;}j0=j1;}while(p[j0]);do{int j1=way[j0];p[j0]=p[j1];j0=j1;}while(j0);}for(int j=1;j<=m;j++)res[p[j]-1]=j-1;return res;}
// Exact bill penalty of forcing consecutive i,j in unconstrained Smith schedule.
I arcCost(int i,int j){I oo=O[i]+O[j],pp=P[i]+P[j];int a=0,b=n;while(a<b){int c=(a+b)/2,k=smith[c];if(1LL*O[k]*pp<=oo*P[k])a=c+1;else b=c;}I before=PSO[a],after=PSP[n]-PSP[a];if(smithPos[i]<a)before-=O[i];else after-=P[i];if(smithPos[j]<a)before-=O[j];else after-=P[j];I forced=1LL*O[i]*P[j]+before*pp+oo*after;
 I old=0;for(int k:{i,j}){int t=smithPos[k];old+=PSO[t]*P[k]+1LL*O[k]*(PSP[n]-PSP[t+1]);}old-=min(1LL*O[i]*P[j],1LL*O[j]*P[i]);return max<I>(0,forced-old);}
void build_affinity(double h,double mu){h=max(100000.,h);smith.resize(n);iota(smith.begin(),smith.end(),0);sort(smith.begin(),smith.end(),[](int i,int j){I a=1LL*O[i]*P[j],b=1LL*O[j]*P[i];return a!=b?a<b:i<j;});for(int t=0;t<n;t++){int i=smith[t];smithPos[i]=t;PSO[t+1]=PSO[t]+O[i];PSP[t+1]=PSP[t]+P[i];}
 vector<vector<double>>a(n+1,vector<double>(n+1,DNEG));for(int i=0;i<n;i++){if(!L[i]&&anc[i].none())a[n][i]=0;if(H[i]==n-1&&desc[i].none())a[i][n]=0;for(int j=0;j<n;j++)if(i!=j&&!anc[i][j]&&!(desc[i]&anc[j]).any()&&max(L[i],L[j]-1)<=min(H[i],H[j]-1))a[i][j]=G[i][j]/h-R[i][j]/500000.-mu*arcCost(i,j)/B;}
 auto mm=assignment(a);memset(affinity,0,sizeof(affinity));for(int i=0;i<=n;i++){mate[i]=mm[i];if(i==n||mm[i]==n||a[i][mm[i]]<DNEG/2)continue;int j=mm[i];double x=max(0.,G[i][j]/h-R[i][j]/500000.);I p=llround(B*x); // opportunity surrogate: loss of valuable suggested adjacency
 // A forward cut might only separate the endpoints; a backwards cut makes arc impossible.
 affinity[i][j]+=p;affinity[j][i]+=2*p;}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j)regret[i][j]=max<I>(0,1LL*O[i]*P[j]-min(1LL*O[i]*P[j],1LL*O[j]*P[i]));}
void build_caps(double mu,double weight){for(int i=0;i<n;i++)for(int j=0;j<n;j++)caps[i][j]=llround(mu*regret[i][j]+weight*affinity[i][j]);}
// Recompute arc assignment on each active block, rather than preserving a stale
// global cycle cover after its edges have already been cut. Sum of dense assignment
// complexities over a balanced binary tree stays O(n^3).
double treeMu=1,treeH=1;
void local_caps(const Path&jobs,int offset){int m=jobs.size();Path ord=jobs;sort(ord.begin(),ord.end(),[](int i,int j){I a=1LL*O[i]*P[j],b=1LL*O[j]*P[i];return a!=b?a<b:i<j;});I so[N]={},sp[N]={};int pos[N];bitset<N>ls;for(int k=0;k<m;k++){int i=ord[k];ls[i]=1;pos[i]=k;so[k+1]=so[k]+O[i];sp[k+1]=sp[k]+P[i];}
 auto charge=[&](int i,int j){I oo=O[i]+O[j],pp=P[i]+P[j];int a=0,b=m;while(a<b){int c=(a+b)/2,k=ord[c];if(1LL*O[k]*pp<=oo*P[k])a=c+1;else b=c;}I before=so[a],after=sp[m]-sp[a];for(int k:{i,j})if(pos[k]<a)before-=O[k];else after-=P[k];I v=1LL*O[i]*P[j]+before*pp+oo*after;I old=0;for(int k:{i,j})old+=so[pos[k]]*P[k]+1LL*O[k]*(sp[m]-sp[pos[k]+1]);old-=min(1LL*O[i]*P[j],1LL*O[j]*P[i]);return max<I>(0,v-old);};
 vector<vector<double>>w(m+1,vector<double>(m+1,DNEG));for(int a=0;a<m;a++){int i=jobs[a];if(L[i]<=offset&&offset<=H[i]&&!(anc[i]&ls).any())w[m][a]=0;if(L[i]<=offset+m-1&&offset+m-1<=H[i]&&!(desc[i]&ls).any())w[a][m]=0;for(int b=0;b<m;b++){int j=jobs[b];caps[i][j]=llround(treeMu*regret[i][j]);if(i!=j&&!anc[i][j]&&!(desc[i]&anc[j]).any()&&max({L[i],L[j]-1,offset})<=min({H[i],H[j]-1,offset+m-2}))w[a][b]=G[i][j]/treeH-R[i][j]/500000.-treeMu*charge(i,j)/B;}}
 auto mm=assignment(w);for(int a=0;a<m;a++)if(mm[a]<m&&w[a][mm[a]]>DNEG/2){int i=jobs[a],j=jobs[mm[a]];I gain=llround(B*max(0.,G[i][j]/treeH-R[i][j]/500000.));caps[i][j]+=gain;caps[j][i]+=2*gain;}
}
using Wide=__int128_t;const Wide WINF=Wide(1)<<100;
struct Dinic{struct E{int to,next;Wide c;};int n;vector<E>e;vector<int>head,lev,it,q;Dinic(int n):n(n),head(n,-1),lev(n),it(n),q(n){e.reserve(n*n+4*n);}void add(int a,int b,Wide c){if(!c)return;e.push_back({b,head[a],c});head[a]=e.size()-1;e.push_back({a,head[b],0});head[b]=e.size()-1;}
 bool bfs(int s,int t){fill(lev.begin(),lev.end(),-1);int l=0,r=0;q[r++]=s;lev[s]=0;while(l<r){int u=q[l++];for(int x=head[u];x!=-1;x=e[x].next)if(e[x].c&&lev[e[x].to]<0){lev[e[x].to]=lev[u]+1;q[r++]=e[x].to;}}return lev[t]>=0;}
 Wide dfs(int u,int t,Wide f){if(u==t)return f;for(int&x=it[u];x!=-1;x=e[x].next){E&z=e[x];if(z.c&&lev[z.to]==lev[u]+1){Wide d=dfs(z.to,t,min(f,z.c));if(d){z.c-=d;e[x^1].c+=d;return d;}}}return 0;}
 // Recover a closest-cardinality mincut from the residual mincut lattice.
 vector<char> cut(int s,int t,int target){while(bfs(s,t)){it=head;while(dfs(s,t,WINF)){if(sec()>endtime)throw 1;}}
   vector<char>side(n),sinkReach(n);vector<vector<int>>reverse(n),res(n);
   for(int i=0;i<n;i++){side[i]=lev[i]>=0;for(int x=head[i];x!=-1;x=e[x].next)if(e[x].c){res[i].push_back(e[x].to);reverse[e[x].to].push_back(i);}}
   vector<int>st={t};sinkReach[t]=1;for(int k=0;k<(int)st.size();k++)for(int j:reverse[st[k]])if(!sinkReach[j])sinkReach[j]=1,st.push_back(j);
   int fixed=0;for(int i=0;i<n-2;i++)fixed+=side[i];
   auto freeNode=[&](int i){return !side[i]&&!sinkReach[i];};
   vector<int>df(n,-1),low(n),stack,cc(n,-1);vector<char>on(n);int tick=0,C=0;
   function<void(int)>tarjan=[&](int u){df[u]=low[u]=tick++;stack.push_back(u);on[u]=1;for(int v:res[u])if(freeNode(v)){if(df[v]<0){tarjan(v);low[u]=min(low[u],low[v]);}else if(on[v])low[u]=min(low[u],df[v]);}if(low[u]==df[u]){while(true){int v=stack.back();stack.pop_back();on[v]=0;cc[v]=C;if(v==u)break;}C++;}};
   for(int i=0;i<n-2;i++)if(freeNode(i)&&df[i]<0)tarjan(i);if(!C)return side;
   vector<vector<int>>nodes(C),dag(C),rev(C);vector<bitset<N>>has(C);for(int i=0;i<n-2;i++)if(cc[i]>=0){nodes[cc[i]].push_back(i);for(int j:res[i])if(cc[j]>=0&&cc[j]!=cc[i]&&!has[cc[i]][cc[j]]){has[cc[i]][cc[j]]=1;dag[cc[i]].push_back(cc[j]);rev[cc[j]].push_back(cc[i]);}}
   vector<char>seen(C);vector<vector<int>>weak;for(int i=0;i<C;i++)if(!seen[i]){vector<int>q={i};seen[i]=1;for(int k=0;k<(int)q.size();k++){int u=q[k];for(int v:dag[u])if(!seen[v])seen[v]=1,q.push_back(v);for(int v:rev[u])if(!seen[v])seen[v]=1,q.push_back(v);}weak.push_back(move(q));}
   vector<vector<int>>order(weak.size()),sizes(weak.size());vector<int>deg(C);for(int i=0;i<C;i++)deg[i]=dag[i].size();for(int h=0;h<(int)weak.size();h++){vector<int>q;for(int i:weak[h])if(!deg[i])q.push_back(i);sizes[h].push_back(0);for(int z=0;z<(int)q.size();z++){int u=q[z];order[h].push_back(u);sizes[h].push_back(sizes[h].back()+nodes[u].size());for(int x:rev[u])if(!--deg[x])q.push_back(x);}}
   int free=0;for(auto&v:nodes)free+=v.size();vector<vector<int>>choose(weak.size()+1,vector<int>(free+1,-1));choose[0][0]=0;for(int h=0;h<(int)weak.size();h++)for(int x=0;x<=free;x++)if(choose[h][x]>=0)for(int k=0;k<(int)sizes[h].size();k++)if(x+sizes[h][k]<=free&&choose[h+1][x+sizes[h][k]]<0)choose[h+1][x+sizes[h][k]]=k;
   int x=0;for(int j=0;j<=free;j++)if(choose.back()[j]>=0&&abs(fixed+j-target)<abs(fixed+x-target))x=j;
   for(int h=int(weak.size())-1;h>=0;h--){int k=choose[h+1][x];for(int z=0;z<k;z++)for(int i:nodes[order[h][z]])side[i]=1;x-=sizes[h][k];}
   // Verify source side closure in residual network.
   for(int i=0;i<n;i++)if(side[i])for(int j:res[i])assert(side[j]);return side;
 }

};
long long cutcalls=0,exactsize=0,repairs=0,splits=0,nodecount=0,trees=0;I actualcut(const Path&jobs,const vector<char>&side){I z=0;int m=jobs.size();for(int i=0;i<m;i++)if(side[i])for(int j=0;j<m;j++)if(!side[j])z+=caps[jobs[i]][jobs[j]];return z;}
struct Cut{vector<char>side;int size;I obj;long double lambda;};
Cut solve_cut(const Path&jobs,int offset,int k,I lambda,I den=1){int m=jobs.size();Dinic flow(m+2);int source=m,sink=m+1;int id[N];fill(id,id+n,-1);for(int i=0;i<m;i++)id[jobs[i]]=i;
 for(int i=0;i<m;i++){int a=jobs[i];if(H[a]<offset+k)flow.add(source,i,WINF);if(L[a]>=offset+k)flow.add(i,sink,WINF);if(lambda>0)flow.add(i,sink,lambda);else flow.add(source,i,-lambda);for(int b:pre[a])if(id[b]>=0)flow.add(i,id[b],WINF);for(int j=0;j<m;j++)if(i!=j)flow.add(i,j,Wide(den)*caps[a][jobs[j]]);}
 auto s=flow.cut(source,sink,k);s.resize(m);++cutcalls;int sz=accumulate(s.begin(),s.end(),0);return {s,sz,actualcut(jobs,s),static_cast<long double>(lambda)/den};}
// Hall interval frontier within [offset,offset+m). If a feasible schedule exists,
// every step can choose a released predecessor-ready task with deadline <= first tight Hall endpoint.
// Prefer target membership for a proposed split, then exact marginal cut cost.
Path hall(const Path&jobs,int offset,int k,const vector<char>*target,bool wantCut,double w=0){int m=jobs.size(),ed=offset+m;int id[N],deg[N]={},count[N]={};fill(id,id+n,-1);vector<char>used(m);vector<I>delta(m);for(int i=0;i<m;i++)id[jobs[i]]=i;for(int i=0;i<m;i++){int a=jobs[i];for(int b:pre[a])if(id[b]>=0)deg[i]++;count[min(H[a],ed-1)]++;if(wantCut)for(int j=0;j<m;j++)delta[i]+=caps[a][jobs[j]];}
 Path path;I remO=0,remP=0;for(int a:jobs)remO+=O[a],remP+=P[a];for(int t=offset;t<offset+k;t++){int tight=ed-1,num=0;for(int j=t;j<ed;j++){num+=count[j];if(num>=j-t+1){tight=j;break;}}int b=-1;double bst=-1e90;int lab=-1;for(int i=0;i<m;i++)if(!used[i]&&!deg[i]){int a=jobs[i];if(L[a]>t||min(H[a],ed-1)>tight)continue;int l=target?(*target)[i]:0;double score=wantCut?-double(delta[i]):-(double(O[a])*remP-double(P[a])*remO)*w/B+(path.empty()?0.:G[path.back()][a]/tangent-R[path.back()][a]/500000.);if(l>lab||(l==lab&&score>bst)){lab=l;bst=score;b=i;}}if(b<0)return {};int a=jobs[b];path.push_back(a);used[b]=1;count[min(H[a],ed-1)]--;remO-=O[a];remP-=P[a];for(int j:post[a])if(id[j]>=0)deg[id[j]]--;if(wantCut)for(int j=0;j<m;j++)delta[j]-=caps[a][jobs[j]]+caps[jobs[j]][a];}return path;}
// Check actual full interval matching/precedence with EDF (cost-blind).
bool schedulable(const Path&jobs,int offset){int m=jobs.size(),ed=offset+m;int deg[N]={},id[N];fill(id,id+n,-1);for(int i=0;i<m;i++)id[jobs[i]]=i;for(int i=0;i<m;i++)for(int b:pre[jobs[i]])if(id[b]>=0)deg[i]++;for(int t=offset;t<ed;t++){int b=-1;for(int i=0;i<m;i++)if(deg[i]==0&&L[jobs[i]]<=t&&(b<0||H[jobs[i]]<H[jobs[b]]))b=i;if(b<0||H[jobs[b]]<t)return false;deg[b]=-1;for(int j:post[jobs[b]])if(id[j]>=0)deg[id[j]]--;}return true;}
pair<Path,Path> partition(const Path&jobs,int offset,int k){int m=jobs.size();++splits;if(sec()>endtime)throw 1;
 auto make=[&](const vector<char>&s){pair<Path,Path>p;for(int i=0;i<m;i++)(s[i]?p.first:p.second).push_back(jobs[i]);return p;};
 I best=INF;vector<char>chosen;auto consider=[&](const Cut&z){vector<char>s=z.side;if(z.size==k){auto p=make(s);if(!schedulable(p.first,offset)||!schedulable(p.second,offset+k))s.clear();else ++exactsize;}else s.clear();if(s.empty()){++repairs;auto a=hall(jobs,offset,k,&z.side,true);if(int(a.size())!=k)return;bitset<N>chosen;for(int i:a)chosen[i]=1;for(int i:jobs)s.push_back(chosen[i]);}I v=actualcut(jobs,s);if(v<best){best=v;chosen=move(s);}};
 Cut z=solve_cut(jobs,offset,k,0);consider(z);if(z.size==k&&best==z.obj)return make(chosen);
 I bound=1;for(int i=0;i<m;i++){I s=0;for(int j=0;j<m;j++)s+=caps[jobs[i]][jobs[j]]+caps[jobs[j]][jobs[i]];bound=max(bound,s+1);}
 Cut l=z,r=z;if(z.size>k){r=solve_cut(jobs,offset,k,bound);consider(r);}else if(z.size<k){l=solve_cut(jobs,offset,k,-bound);consider(l);}else{ // correct cardinality but failed scheduling: retain repaired set.
   if(!chosen.empty())return make(chosen);
 }
 for(int it=0;it<5&&l.size>k&&r.size<k&&r.lambda-l.lambda>1e-7;it++){
   I num=r.obj-l.obj,den=l.size-r.size;long double x=static_cast<long double>(num)/den;if(x<=l.lambda+1e-9L||x>=r.lambda-1e-9L)break;Cut v=solve_cut(jobs,offset,k,num,den);consider(v);if(v.size==k){if(best==v.obj)break;else break;}if(v.size>k)l=move(v);else r=move(v);
 }
 if(chosen.empty()){auto a=hall(jobs,offset,k,nullptr,true);if(int(a.size())!=k)throw runtime_error("Hall repair failed");bitset<N>s;for(int i:a)s[i]=1;for(int i:jobs)chosen.push_back(s[i]);}
 return make(chosen);
}
struct Cell{double val=DNEG;int a=-1,b=-1,ori=0;Path route;};
struct Node{Path jobs;int offset;unique_ptr<Node>left,right;bool allowReverse=false;vector<vector<Cell>>dp;int m()const{return jobs.size();}};
unique_ptr<Node> build_tree(Path jobs,int offset){++nodecount;auto v=make_unique<Node>();v->jobs=move(jobs);v->offset=offset;int m=v->m();if(m<=7)return v;int k=m/2;local_caps(v->jobs,offset);auto [a,b]=partition(v->jobs,offset,k);v->allowReverse=true;for(int i:v->jobs)if(L[i]>offset||H[i]<offset+m-1)v->allowReverse=false;if(v->allowReverse){bitset<N>bs;for(int i:b)bs[i]=1;for(int i:a)if((desc[i]&bs).any()){v->allowReverse=false;break;}}v->left=build_tree(move(a),offset);v->right=build_tree(move(b),offset+k);v->jobs=v->left->jobs;v->jobs.insert(v->jobs.end(),v->right->jobs.begin(),v->right->jobs.end());return v;}
double arc(int i,int j){return G[i][j]/tangent-R[i][j]/500000.;}
void dp_tree(Node*v){if(sec()>endtime)throw 1;int m=v->m();v->dp.assign(m,vector<Cell>(m));if(!v->left){int id[N];fill(id,id+n,-1);for(int i=0;i<m;i++)id[v->jobs[i]]=i;int mask[N]={};for(int i=0;i<m;i++)for(int j:pre[v->jobs[i]])if(id[j]>=0)mask[i]|=1<<id[j];Path p;
 function<void(int,int,int,I,double)>dfs=[&](int seen,int first,int last,I tok,double score){if(seen==(1<<m)-1){Cell&c=v->dp[first][last];if(score>c.val){c.val=score;c.route=p;}return;}int t=v->offset+__builtin_popcount((unsigned)seen);for(int i=0;i<m;i++)if(!(seen>>i&1)&&!(mask[i]&~seen)){int a=v->jobs[i];if(t<L[a]||t>H[a])continue;double z=score-eta*tok*P[a]/B+(last<0?0.:arc(v->jobs[last],a));p.push_back(a);dfs(seen|(1<<i),last<0?i:first,i,tok+O[a],z);p.pop_back();}};dfs(0,-1,-1,0,0);return;}
 dp_tree(v->left.get());dp_tree(v->right.get());
 auto merge=[&](Node*A,Node*B,int ori,int offA,int offB){int a=A->m(),b=B->m();I oa=0,pb=0;for(int i:A->jobs)oa+=O[i];for(int i:B->jobs)pb+=P[i];double cost=eta*oa*pb/::B;vector<vector<double>>z(a,vector<double>(b,DNEG));vector<vector<int>>which(a,vector<int>(b,-1));for(int f=0;f<a;f++)for(int e=0;e<a;e++)if(A->dp[f][e].val>DNEG/2)for(int s=0;s<b;s++){double w=A->dp[f][e].val+arc(A->jobs[e],B->jobs[s]);if(w>z[f][s])z[f][s]=w,which[f][s]=e;}
 for(int f=0;f<a;f++)for(int s=0;s<b;s++)if(which[f][s]>=0)for(int l=0;l<b;l++)if(B->dp[s][l].val>DNEG/2){double w=z[f][s]+B->dp[s][l].val-cost;Cell&c=v->dp[offA+f][offB+l];if(w>c.val){c.val=w;c.a=which[f][s];c.b=s;c.ori=ori;}}};
 int a=v->left->m();merge(v->left.get(),v->right.get(),0,0,a);if(v->allowReverse)merge(v->right.get(),v->left.get(),1,a,0);
}
void reconstruct(Node*v,int f,int l,Path&out){const auto&c=v->dp[f][l];if(!v->left){out.insert(out.end(),c.route.begin(),c.route.end());return;}int a=v->left->m();if(c.ori==0){reconstruct(v->left.get(),f,c.a,out);reconstruct(v->right.get(),c.b,l-a,out);}else{reconstruct(v->right.get(),f-a,c.a,out);reconstruct(v->left.get(),c.b,l,out);}}
Path solve_tree(Node*v,double h,double mu){tangent=max(1.,h);eta=mu;dp_tree(v);Path p;double best=DNEG;int f=-1,l=-1;for(int i=0;i<v->m();i++)for(int j=0;j<v->m();j++)if(v->dp[i][j].val>best){best=v->dp[i][j].val;f=i;l=j;}if(f<0)return p;reconstruct(v,f,l,p);return p;}
int main(int argc,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);read();if(argc>1)endtime=stod(argv[1]);if(argc>2)rng.seed(stoull(argv[2]));Path jobs(n);iota(jobs.begin(),jobs.end(),0);tangent=max(1,Q+85000*(n-1));Path best;Val bv{INF,0,0};auto offer=[&](const Path&p){if(!valid(p))return;Val z=eval(p);if(better(z,bv)){best=p;bv=z;}};if(argc>3){Path p(n);ifstream f(argv[3]);for(int&i:p){f>>i;--i;}offer(p);}for(double w:{0.,.4,1.,2.,5.,15.,50.,1000.,100000.})offer(hall(jobs,0,n,nullptr,false,w));Val initial=bv;
 try{for(int iter=0;iter<4&&sec()<endtime;iter++){double h=max(1LL,Q+bv.g),mu=iter==0?1.:iter==1?4.:iter==2?16.:64.;if(bv.c>B)mu=max(mu,12.);build_affinity(h,mu);build_caps(mu,1.);treeMu=mu;treeH=max(100000.,h);auto tree=build_tree(jobs,0);++trees;for(double m:{mu,max(1.,mu/2),max(1.,mu*2)}){auto p=solve_tree(tree.get(),max(1LL,Q+bv.g),m);offer(p);}if(sec()>endtime)break;}}catch(int){}catch(exception&e){cerr<<"partition failure "<<e.what()<<'\n';}
 if(best.empty()||bv.c>B){cerr<<"UNSOLVED initial bill="<<initial.c<<" cost="<<bv.c<<" B="<<B<<"\n";return 4;}for(int t=0;t<n;t++)cout<<best[t]+1<<(t+1==n?'\n':' ');cerr<<setprecision(12)<<"initial="<<util(initial)<<" final="<<util(bv)<<" trees="<<trees<<" cuts="<<cutcalls<<" exact="<<exactsize<<" repairs="<<repairs<<" splits="<<splits<<" sec="<<sec()<<'\n';return 0;}
