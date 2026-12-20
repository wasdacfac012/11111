// Cyclic successor switches under flat billing, exact restricted-set enumeration
#include <bits/stdc++.h>
#include <sys/resource.h>
using namespace std;
using I=__int128_t;using L=long long;using U=uint64_t;
constexpr int M=501;
int n,Q,a[M],b[M],lo[M],hi[M],g[M][M],r[M][M],width;
L B,C0=0,sumB=0; I K;
U bit[M];
vector<int> pre[M],post[M];
using Clock=chrono::steady_clock; auto start=Clock::now();
double sec(){return chrono::duration<double>(Clock::now()-start).count();}
double deadline=3.95;
L tried=0,pruned=0,held=0,joinPairs=0,queries=0,comps=0,series=0;
bool audit=false,loose=false;
void guard(){if(sec()>deadline)throw runtime_error("time cap");}
struct Pos{int parent,x;};
vector<Pos> path;
struct Lab{L c;int x,t,k;};
I penalty(const Lab&l){return I(l.c)*500000+I(B)*l.t;}
// Exact sign of X exp(-J1/K) - Y exp(-J2/K). Abort on unresolved close ties.
int cmp(int X,int Y,I d){
 ++comps;
 if(X==Y)return X==0?0:(d<0)-(d>0);
 int sg=1;if(X<Y)swap(X,Y),sg=-1,d=-d;
 if(d<=0||Y==0)return sg;
 L u=X-Y,v=X+Y;
 if(I(2)*K*u>=d*v)return sg;
 if(I(2)*K*u*v<=d*(I(v)*v-I(u)*u))return -sg;
 // For d<=2K the ratio >=9 has log>2. Else bound atanh by a positive series.
 if(5*u>=4*v)return sg;
 ++series;
 constexpr I S=I(1)<<56;
 I l=S*u/v,h=l+1,ll=l*l/S,hh=h*h/S+1;
 I bot=0,top=0;
 for(int i=1;i<256;i+=2){
   bot+=2*l/i;top+=2*h/i+1;
   if(bot*K>d*S)return sg;
   l=l*ll/S;h=h*hh/S+1;
   if((top+6*h/(i+2)+1)*K<d*S)return -sg;
 }
 throw runtime_error("insufficient precision");
}
int compare(const Lab&u,const Lab&v,int add=0){
 return cmp(Q+u.x+add,Q+v.x+add,penalty(u)-penalty(v));
}
int val(){string x;cin>>x;auto p=x.find('.');if(p==string::npos)return 1000*stoi(x);
 string t=x.substr(p+1)+"000";return (p?1000*stoi(x.substr(0,p)):0)+stoi(t.substr(0,3));}
void read(){
 int c;cin>>n>>c>>B;if(n<2||n>500||B<=0||B>1000000000000000LL)throw runtime_error("unsupported input");
 K=I(B)*500000;
 for(int i=0;i<n;i++){Q+=val();int p;cin>>a[i]>>b[i]>>p;sumB+=b[i];C0+=L(a[i])*p+L(b[i])*c;}
 for(auto &m:{g,r})for(int i=0;i<n;i++)for(int j=0;j<n;j++)m[i][j]=val();
 int e;cin>>e;while(e--){int x,y;cin>>x>>y;--x;--y;pre[y].push_back(x);post[x].push_back(y);}
 vector<int>list(n);iota(list.begin(),list.end(),0);
 vector<int> deg(n);queue<int> ready;
 for(int i:list){cin>>lo[i]>>hi[i];--lo[i];--hi[i];if(!(deg[i]=int(pre[i].size())))ready.push(i);}
 vector<int> topo;
 while(!ready.empty()){
    int x=ready.front();ready.pop();topo.push_back(x);
    for(int y:post[x]){lo[y]=max(lo[y],lo[x]+1);if(!--deg[y])ready.push(y);}
 }
 if(topo.size()!=size_t(n))throw runtime_error("cycle");
 for(int j=n-1;j>=0;j--){int x=topo[j];for(int y:post[x])hi[x]=min(hi[x],hi[y]-1);if(lo[x]>hi[x])throw runtime_error("empty window");}
 L cap=C0;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++){
   L x=L(a[i])*b[j],y=L(a[j])*b[i];
   cap+=hi[i]<=lo[j]?x:hi[j]<=lo[i]?y:max(x,y);
 }
 loose=cap<=B;
}
constexpr int MaxK=8;
struct Move{
 int k,t[3],x,y; L w;
};
int P[M+1],backpos[M],H;
vector<int> initial,winning;
Lab base,best;
double points(const Lab&q){return 100.*(Q+q.x)/(Q+100000.*(n-1))*exp(-q.c/double(B)-q.t/500000.);}
Lab assess(const vector<int>&p){
 Lab v{C0,0,0,0};bool seen[M]{};int u=n;L o=0;
 if(int(p.size())!=n)throw logic_error("invalid anchor "+to_string(n)+" vs "+to_string(p.size()));
 for(int i=0;i<n;i++){
    int j=p[i];
    if(j<0||j>=n||seen[j]||lo[j]>i||hi[j]<i)throw logic_error("invalid visit");
    for(int x:pre[j])if(!seen[x])throw logic_error("pred");
    seen[j]=true;
    v.x+=g[u][j];v.t+=r[u][j];v.c+=o*b[j];o+=a[j];u=j;
 }
 if(v.c>B)throw logic_error("infeasible anchor bill");
 return v;
}
int A[M][M],Z[M][M],R[M+1][M+1],G[M][M],T[M][M];
bool usable[M][M];
int rect(int l,int h,int k,int m){
 return R[h][m]-R[l][m]-R[h][k]+R[l][k];
}
void init(){
 for(int i=0;i<n;i++){
   if(L(a[i])*b[0]!=L(a[0])*b[i])throw runtime_error("requires equal-ratio jobs");
   P[i]=initial[i];backpos[P[i]]=i;
 }
 P[n]=n;H=Q+base.x;
 if(!H)throw runtime_error("requires nonzero anchor gain");
 memset(R,0,sizeof(R));
 for(int v=0;v<n;v++)for(int u:pre[v])R[backpos[u]+1][backpos[v]+1]=1;
 for(int i=1;i<=n;i++)for(int j=1;j<=n;j++)R[i][j]+=R[i-1][j]+R[i][j-1]-R[i-1][j-1];
 for(int i=0;i<=n;i++){
   A[i][i]=-100000;Z[i][i]=100000;
   for(int j=i;j<n;j++){A[i][j+1]=max(A[i][j],lo[P[j]]-j);Z[i][j+1]=min(Z[i][j],hi[P[j]]-j);}
   for(int j=0;j<=n;j++){
     int u=i==0?n:P[i-1],v=P[j];
     G[i][j]=g[u][v]-g[u][P[i]];T[i][j]=r[u][v]-r[u][P[i]];
     usable[i][j]=u!=v&&(u==n?lo[v]==0:v==n?hi[u]==n-1:lo[u]+1<=hi[v]&&hi[u]+1>=lo[v]);
   }
 }
}
L nodes=0,candidates=0,fails=0,cuts=0,positive=0,accepted=0,cleaned=0,nonlinear=0,pools=0;
vector<Move> options;
int X[M],Y[M],pred[M],suc[M],mark[M];
U available[M],clash[64];
int length,dis[3*MaxK],succ[M],sortd[3*MaxK+1],orderL[3*MaxK+1],orderR[3*MaxK+1];
void markEndpoints(U mask){
 int last=0;
 for(int i=0;i<=n;i++){
   pred[i]=last;
   if(mask&available[i])last=i;
 }
 last=n;
 for(int j=n;j>=0;j--){
   suc[j]=last;
   if(mask&available[j])last=j;
 }
}
bool fits(const Move& z){
 for(int t=0;t<z.k;t++){
    int i=z.t[t],j=z.t[(t+1)%z.k],l=pred[i],h=suc[j];
    // Fixed runs [l,i),[j,h) must form a contiguous segment.
    if(max(A[l][i]+i,A[j][h]+j)>min(Z[l][i]+i,Z[j][h]+j))return false;
    if(j<i&&(l<h||rect(j,h,l,i)))return false;
 }
 return true;
}
bool complete(int k,int x,int y){
 ++candidates;
 copy_n(dis,k,sortd);
 sort(sortd,sortd+k);sortd[k]=n;
 int t=0,i=0,num=0;
 for(int q=0;q<=k;q++){
   int z=(q==0?0:int(upper_bound(sortd,sortd+k,i)-sortd));
   int j=sortd[z];
   if(t-i<A[i][j]||t-i>Z[i][j])return false;
   for(int a=0;a<num;a++)
     if(j<=orderL[a]&&rect(i,j,orderL[a],orderR[a]))return false;
   if(i!=j){orderL[num]=i;orderR[num++]=j;}
   t+=j-i;
   if(z==k){
     if(q!=k||t!=n)return false;
     break;
   }
   i=succ[j];
 }
 if(t!=n)return false;
 ++positive;
 Lab v{base.c,base.x+x,base.t+y,0};
 if(compare(v,best)<=0)return true;
 vector<int> ans;
 for(int h=0;h<num;h++)ans.insert(ans.end(),P+orderL[h],P+orderR[h]);
 Lab proof=assess(ans);
 if(proof.c!=v.c||proof.x!=v.x||proof.t!=v.t)throw logic_error("score mismatch");
 accepted++;best=v;winning=move(ans);
 return true;
}
void dfs(U mask,int left,int k,int x,int y,L w,int parity){
 if((++nodes&8191)==0)guard();
 if(k&&parity==0&&w>0){
    if(I(2)*max(H,H+x)*w>=I(500000)*x*x)complete(k,x,y);
    else ++nonlinear;
 }
 if(!left)return;
 while(mask){
   int j=__builtin_ctzll(mask);mask&=mask-1;
   const auto&z=options[j];
   if(w+z.w+(left-1)*max<L>(0,z.w)<=0)break;
   U rest=mask&~clash[j];
   if(left==1&&(parity^(z.k==2)))continue;
   for(int a=0;a<z.k;a++){
      dis[k+a]=z.t[a];
      succ[z.t[a]]=z.t[(a+1)%z.k];
   }
   dfs(rest,left-1,k+z.k,x+z.x,y+z.y,w+z.w,parity^(z.k==2));
 }
}
void search(int l,int h,int mode,int limit,int d){
 options.clear();
 auto add=[&](int i,int j,int m){
   if(!usable[i][j])return;
   int x=G[i][j],y=T[i][j];
   if(m==-1){
     if(!usable[j][i])return;
     x+=G[j][i];y+=T[j][i];
   }else{
     if(!usable[j][m]||!usable[m][i])return;
     x+=G[j][m]+G[m][i];y+=T[j][m]+T[m][i];
   }
   options.push_back({m==-1?2:3,{i,j,m},x,y,L(500000)*x-L(H)*y});
 };
 for(int i=l;i<h;i++){
   for(int j=i+1;j<h;j++){
     if(mode!=3)add(i,j,-1);
     if(mode!=2)for(int k=j+1;k<h;k++){add(i,j,k);add(i,k,j);}
   }
   if(options.size()>50000){
     nth_element(options.begin(),options.begin()+limit,options.end(),[](auto&x,auto&y){return x.w>y.w;});
     options.resize(limit);
   }
 }
 int z=min(limit,int(options.size()));
 partial_sort(options.begin(),options.begin()+z,options.end(),[](auto&x,auto&y){return x.w>y.w;});options.resize(z);
 if(!z||options[0].w<=0)return;
 pools++;
 fill_n(available,n+1,0);
 for(int i=0;i<z;i++)for(int j=0;j<options[i].k;j++)available[options[i].t[j]]|=U(1)<<i;
 U mask=(U(1)<<z)-1;
 while(mask){
   U old=mask;markEndpoints(mask);
   for(int i=0;i<z;i++)if((mask>>i&1)&&!fits(options[i]))mask^=U(1)<<i,cleaned++;
   if(old==mask)break;
 }
 if(!mask)return;
 for(int i=0;i<z;i++){
    clash[i]=0;for(int j=0;j<options[i].k;j++)clash[i]|=available[options[i].t[j]];
 }
 dfs(mask,d,0,0,0,0,0);
}
int main(int argc,char**argv){
 bool done=false;
 try{
   ios::sync_with_stdio(false);cin.tie(nullptr);read();
   if(argc<2)throw runtime_error("supply a feasible anchor file");
   int j;ifstream f(argv[1]);while(f>>j)initial.push_back(j-1);
   if(!f.eof())throw logic_error(string("anchor missing ")+argv[1]);
   winning=initial;best=base=assess(initial);init();
   if(argc>=3)deadline=stod(argv[2]);
   if(argc>=4){search(0,n+1,0,63,stoi(argv[3]));done=true;}
   else{
     for(int mode:{2,3,0})for(int width:{72,42,23,16,32,120,57,95,36,52,85,27}){
       for(int left=0;left+4<=n;left+=max(1,width/4)){
         guard();search(left,min(n+1,left+width),mode,63,6);
       }
     }
     done=true;
   }
 }catch(const exception&e){cerr<<"stop="<<quoted(e.what())<<" ";if(string(e.what())!="time cap")return 2;}
 for(int i=0;i<n;i++)cout<<winning[i]+1<<(i==n-1?'\n':' ');
 cerr<<setprecision(14)<<"exhausted="<<done<<" ref="<<points(base)<<" best="<<points(best)<<" delta="<<points(best)-points(base)<<" pools="<<pools<<" removed="<<cleaned<<" nodes="<<nodes<<" checked="<<candidates<<" valid="<<positive<<" updated="<<accepted<<" nonlinear="<<nonlinear<<" seconds="<<sec()<<'\n';
}
