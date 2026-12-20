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
// Hold the original runs between selected cuts but allow arbitrary ordering
// within the released interval. State (S,last), actual rank=left+len(S).
constexpr int W=13,MS=1<<W;
constexpr L neg=-1000000000000000LL;
L delta[M][M],passes=0,states=0,tests=0,repairs=0,positive=0,improved=0,selected=0,boundCuts=0,safeCuts=0,leaves=0;
int u[W+1],sizeM[MS],need[W],w,full,order[W+1],loX,hiX,first[MS],last[MS];
struct Label{ L d;int x,t;};
Label dp[MS][W+1];

void restore(int m,int l,int dx,int dr,int count){
 if((++tests%16384)==0)guard();
 auto v=dp[m][l];
 if(v.d+L(500000)*dx-L(H)*dr<=0)return;
 int low=max(loX,H+dx+first[m]),high=min(hiX,H+dx+last[m]);
 if(low>high){++safeCuts;return;}
 if(!m){
    ++leaves;
    Lab z{base.c,base.x+dx,base.t+dr,0};if(compare(z,best)<=0)return;
    vector<int> p(P,P+u[0]);
    for(int i=count-1;i>=0;i--){int j=order[i];p.insert(p.end(),P+u[j],P+u[j+1]);}
    p.insert(p.end(),P+u[w],P+n);
    Lab c=assess(p);
    if(c.x!=z.x||c.t!=z.t||c.c!=z.c)throw logic_error("independent reconstruction");
    winning=p;best=z;improved++;return;
 }
 int a=l-1;
 order[count]=a;
 int before=m^(1<<a);
 // The suffix is already fixed. Only positive-scalar completions can improve.
 for(int r=before?before<<1:1;r;r&=r-1){
    int h=__builtin_ctz(r);
    auto z=dp[before][h];if(z.d==neg)continue;
    int dg=G[u[h]][u[a]],dt=T[u[h]][u[a]];
    if(z.d+delta[u[h]][u[a]]+L(500000)*dx-L(H)*dr<=0){++boundCuts;continue;}
    restore(before,h,dx+dg,dr+dt,count+1);
 }
}
void optimize(vector<int> cuts){
 ++passes;
 sort(cuts.begin(),cuts.end());w=cuts.size()-1;full=(1<<w)-1;
 copy(cuts.begin(),cuts.end(),u);
 for(int j=0;j<w;j++){
    need[j]=0;
    for(int i=0;i<j;i++)if(rect(u[i],u[i+1],u[j],u[j+1]))need[j]|=1<<i;
 }
 first[0]=last[0]=0;sizeM[0]=u[0];
 dp[0][0]={0,0,0};
 for(int s=1;s<=full;s++){
    int i=__builtin_ctz(s);sizeM[s]=sizeM[s&(s-1)]+u[i+1]-u[i];
    first[s]=100000000;last[s]=-100000000;
    for(int t=s;t;t&=t-1)dp[s][__builtin_ctz(t)+1].d=neg;
 }
 for(int s=0;s<full;s++){
    if(first[s]>last[s])continue;
    ++states;
    for(int t=full^s;t;t&=t-1){
       int i=__builtin_ctz(t),j=u[i],k=u[i+1],shift=sizeM[s]-j;
       if((need[i]&~s)||shift<A[j][k]||shift>Z[j][k])continue;
       int nxt=s|(1<<i);auto &z=dp[nxt][i+1];
       for(int a=s?s<<1:1;a;a&=a-1){
         int b=__builtin_ctz(a),x=u[b];
         auto v=dp[s][b];if(v.d==neg)continue;
         L d=v.d+delta[x][j];
         if(d>z.d)z={d,v.x+G[x][j],v.t+T[x][j]};
         first[nxt]=min(first[nxt],first[s]+G[x][j]);
         last[nxt]=max(last[nxt],last[s]+G[x][j]);
       }
    }
 }
 L gap=neg;
 for(int i=1;i<=w;i++)if(dp[full][i].d!=neg)gap=max(gap,dp[full][i].d+delta[u[i]][u[w]]);
 if(gap<0)throw logic_error("lost anchor");
 if(!gap)return;
 ++positive;
 auto possible=[&](int x){return I(2)*max(x,H)*gap>=I(500000)*(x-H)*(x-H);};
 int l=1,h=H;while(l<h){int m=(l+h)/2;if(possible(m))h=m;else l=m+1;}
 loX=l;l=H;h=Q+100000*(n-1);
 while(l<h){int m=(l+h+1)/2;if(possible(m))l=m;else h=m-1;}
 hiX=l;
 for(int i=1;i<=w;i++)if(dp[full][i].d!=neg)
    restore(full,i,G[u[i]][u[w]],T[u[i]][u[w]],0);
}
struct Proposal{int i,j,k;L d;};
vector<Proposal> list1;
void candidates(){
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)delta[i][j]=L(500000)*G[i][j]-L(H)*T[i][j];
 list1.clear();
 for(int i=0;i<n;i++){
    for(int j=i+1;j<n;j++)if(usable[i][j]){
      for(int k=j+1;k<=n;k++)if(usable[j][k]&&usable[k][i]){
         L d=delta[i][j]+delta[j][k]+delta[k][i];
         if(d>0)list1.push_back({i,j,k,d});
      }
    }
    if(list1.size()>500000)throw runtime_error("proposal cap");
 }
 sort(list1.begin(),list1.end(),[](auto a,auto b){return a.d>b.d;});
 selected=list1.size();
}
bool compatible(int l,int i,int j,int h){
 if(max(A[l][i]+i,A[j][h]+j)>min(Z[l][i]+i,Z[j][h]+j))return false;
 if(j<i&&(l<h||rect(j,h,l,i)))return false;
 return true;
}
mt19937_64 rnd(21845899);
int Kcuts=11;
L splitCost(int i){
 if(i==0||i==n)return -15000000000LL;
 return L(500000)*g[P[i-1]][P[i]]-L(H)*r[P[i-1]][P[i]];
}
void grow(Proposal z,int iter){
 vector<int> cuts{z.i,z.j,z.k};bool chosen[M]{};
 for(int c:cuts)chosen[c]=true;
 int move[]={z.i,z.j,z.k,z.i};
 int bound=min(Kcuts,n+1);
 while(int(cuts.size())<bound){
   int pick=-1;L gain=neg;
   int low=0,high=n;
   // If a requested jump joins incompatible old runs, at least one old edge
   // in their union must be cut. Pick the shortest such disjunction.
   int best=100000,L0=0,R0=0,L1=0,R1=0;
   for(int q=0;q<3;q++){
     int i=move[q],j=move[q+1],l=0,h=n;
     for(int c:cuts){if(c<i)l=max(l,c);if(c>j)h=min(h,c);}
     if(compatible(l,i,j,h))continue;
     int len=i-l+h-j;
     if(len<best)best=len,L0=l+1,R0=i,L1=j+1,R1=h;
   }
   if(best==100000){
     int extra=max(12,(z.k-z.i)/4);
     low=max(0,z.i-extra);high=min(n,z.k+extra);
   }
   for(int c=low;c<=high;c++)if(!chosen[c]){
      if(best!=100000&&!(L0<=c&&c<R0)&&!(L1<=c&&c<R1))continue;
      L in=neg,out=neg;
      for(int k:cuts){
        if(usable[c][k])out=max(out,delta[c][k]);
        if(usable[k][c])in=max(in,delta[k][c]);
      }
      L a=(in>neg&&out>neg?in+out:-100000000000LL)-splitCost(c)/2;
      if(iter)a+=L(rnd()%40000000000ULL);
      if(a>gain)gain=a,pick=c;
   }
   if(pick<0)break;
   if(best!=100000)++repairs;
   chosen[pick]=true;cuts.push_back(pick);
 }
 optimize(cuts);
}
struct Cue{int i,j,s;L score;};
vector<Cue> cues;
// The crossing job at old index j is assigned a proposed absolute rank t.
// Find the longest left and right old runs that tolerate the required shifts.
// Mark the first old boundary that must open on either side.
void growJump(Cue q,int iteration){
 int i=q.i,j=q.j;
 int low=max({0,i?lo[P[i-1]]+1:0,j<n?lo[P[j]]:n});
 int high=min({n,i?hi[P[i-1]]+1:0,j<n?hi[P[j]]:n});
 if(low>high)return;
 int t=clamp(q.s,low,high);
 int L0=max(0,min(i,j)-12),R0=min(n,max(i,j)+12);
 vector<int> cuts;bool seen[M]{};
 auto take=[&](int c){if(c>=0&&c<=n&&!seen[c])cuts.push_back(c),seen[c]=true;};
 take(i);take(j);
 int l=i,h=j;
 while(l>L0&&(i<j||l>j)&&lo[P[l-1]]<=t-i+l-1&&t-i+l-1<=hi[P[l-1]])--l;
 while(h<R0&&(i<j||h<i)&&lo[P[h]]<=t-j+h&&t-j+h<=hi[P[h]])++h;
 // If an old run has to open, every old edge from the first violating
 // assignment up to the proposed junction is a candidate breakpoint.
 auto weak=[&](int a,int b){
    int pick=-1;L v=neg;
    for(int c=a;c<b;c++)if(!seen[c]){
      L score=-splitCost(c);
      for(int k:cuts)score=max(score,max(usable[k][c]?delta[k][c]-splitCost(c):neg,
                                          usable[c][k]?delta[c][k]-splitCost(c):neg));
      if(iteration)score+=L(rnd()%25000000000ULL);
      if(score>v)v=score,pick=c;
    }
    return pick;
 };
 if(l>L0)take(weak(l,i));
 if(h<R0)take(weak(j+1,h+1));
 take(t);
 if(i>j)take(weak(j+1,i));
 int bound=min(Kcuts,R0-L0+1);
 while(int(cuts.size())<bound){
    L gain=neg;int pick=-1;
    for(int x=L0;x<=R0;x++)if(!seen[x]){
        L in=neg,out=neg;
        for(int c:cuts){
           if(usable[x][c])out=max(out,delta[x][c]);
           if(usable[c][x])in=max(in,delta[c][x]);
        }
        L s=in+out;
        if(in==neg||out==neg)s=-100000000000LL;
        s-=splitCost(x)/2;
        if(iteration)s+=L(rnd()%30000000000ULL);
        if(s>gain)gain=s,pick=x;
    }
    if(pick<0)break;
    take(pick);
 }
 if(cuts.size()>=3&&cuts.size()<=W+1)optimize(cuts);
}
void propose(){
 for(int i=0;i<=n;i++)for(int j=max(0,i-90);j<=min(n,i+90);j++)
   if(i!=j&&usable[i][j]&&delta[i][j]>0){
      L f=delta[i][j]-L(140000000)*abs(i-j);
      cues.push_back({i,j,(i+j)/2,f});
   }
 sort(cues.begin(),cues.end(),[](auto&x,auto&y){return x.score>y.score;});
 for(int t=0;t<3;t++){
   int cnt=0;
   for(auto q:cues){
      guard();if(++cnt>1100)break;
      if(t)q.s=t==1?q.i:q.j;
      growJump(q,t);
   }
 }
}

int main(int argc,char**argv){
 bool done=false;
 try{
   ios::sync_with_stdio(false);cin.tie(nullptr);read();
   if(argc<2)throw runtime_error("supply a feasible anchor file");
   int j;ifstream f(argv[1]);while(f>>j)initial.push_back(j-1);
   if(!f.eof())throw logic_error("bad anchor file");
   winning=initial;best=base=assess(initial);init();
   if(argc>=3)deadline=stod(argv[2]);
   candidates();
   if(argc>=4){
      Kcuts=min(W+1,stoi(argv[3]));
      if(Kcuts<3)throw logic_error("cut count");
      if(n<=W&&Kcuts==n+1){vector<int> c(n+1);iota(c.begin(),c.end(),0);optimize(c);done=true;}
   }
   if(!done)for(int t=0;t<4;t++)for(auto z:list1){guard();grow(z,t);}
   if(!done)propose();
   done=true;
 }catch(const exception&e){cerr<<"stop="<<quoted(e.what())<<" ";if(string(e.what())!="time cap")return 2;}
 for(int i=0;i<n;i++)cout<<winning[i]+1<<(i==n-1?'\n':' ');
 cerr<<setprecision(14)<<"exhausted="<<done<<" ref="<<points(base)<<" best="<<points(best)<<" delta="<<points(best)-points(base)<<" cues="<<cues.size()<<" proposals="<<selected<<" repairs="<<repairs<<" pools="<<passes<<" subsets="<<states<<" positive="<<positive<<" hits="<<improved<<" bound="<<boundCuts<<" safe="<<safeCuts<<" leaves="<<leaves<<" sec="<<sec()<<'\n';
}
