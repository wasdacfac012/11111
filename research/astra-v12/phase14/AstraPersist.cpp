// Strict global persistency certificates for ordering under true nonlinear score.
// Independent C++17 prototype. No incumbent, historical answers or contest output.
// See wide_next.md; only strict integer certificates issued.
#include <bits/stdc++.h>
using namespace std;using I=long long;using W=__int128_t;
constexpr int MAX=500;constexpr I INF=(1LL<<60);
string str(W x){if(!x)return "0";bool neg=x<0;if(neg)x=-x;string s;while(x){s.push_back('0'+x%10);x/=10;}if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;}
I parseMilli(string s){size_t k=s.find('.');if(k==string::npos)return stoll(s)*1000;string a=s.substr(0,k),b=s.substr(k+1);while(b.size()<3)b+='0';if(b.size()>3)throw runtime_error("precision");return (a.empty()?0:stoll(a))*1000+stoll(b);}
struct Graph{
 int n;vector<bitset<MAX>>s,p;
 Graph(int n):n(n),s(n),p(n){}
 void close(){for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(s[i][k])s[i]|=s[k];for(int i=0;i<n;i++){if(s[i][i])throw runtime_error("cycle");p[i].reset();}for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(s[i][j])p[j].set(i);}
 int pairs()const{int z=0;for(auto&t:s)z+=t.count();return z;}
 int width()const{vector<int>m(n,-1),seen(n);int k=0;for(int i=0;i<n;i++){int stamp=i+1;auto dfs=[&](auto&&dfs,int a)->bool{for(int b=0;b<n;b++)if(s[a][b]&&seen[b]!=stamp){seen[b]=stamp;if(m[b]<0||dfs(dfs,m[b])){m[b]=a;return true;}}return false;};k+=dfs(dfs,i);}return n-k;}
};
struct Cert{int u,v;char type;W cost,z[2];};
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);auto start=chrono::steady_clock::now();
 try{
  int n;I init,B;if(!(cin>>n>>init>>B)||n<1||n>MAX||B<=0)throw runtime_error("size");
  vector<I>O(n),F(n);I Q=0;
  for(int i=0;i<n;i++){string q;I out,fee,post;cin>>q>>out>>fee>>post;Q+=parseMilli(q);O[i]=out;F[i]=fee;if(out<0||fee<0||out>100000000||fee>100000000)throw runtime_error("quantity range");}
  int N=n+1;vector<I>g(N*N),r(N*N);I mxg=0;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){string z;cin>>z;g[i*N+j]=parseMilli(z);if(g[i*N+j]<0||g[i*N+j]>100000000)throw runtime_error("gain range");if(i!=j)mxg=max(mxg,g[i*N+j]);}
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){string z;cin>>z;r[i*N+j]=parseMilli(z);if(r[i*N+j]<0||r[i*N+j]>100000000)throw runtime_error("risk range");}
  Graph base(n);int m;cin>>m;for(int z=0;z<m;z++){int i,j;cin>>i>>j;--i;--j;if(i<0||i>=n||j<0||j>=n)throw runtime_error("edge");base.s[i].set(j);}
  vector<int>lo(n),hi(n);for(int i=0;i<n;i++){cin>>lo[i]>>hi[i];--lo[i];--hi[i];if(lo[i]<0||hi[i]>=n||lo[i]>hi[i])throw runtime_error("window");}if(!cin)throw runtime_error("read");
  base.close();int P0=base.pairs(),W0=base.width();
  // Add only window-implied orders to the reference graph. Keep original
  // input windows in the certificate for independently easy validation.
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&hi[i]<=lo[j])base.s[i].set(j);
  base.close();int P1=base.pairs(),W1=base.width();Graph final=base;
  I h[2]={Q,Q+(n-1)*mxg};
  if(Q<=0||h[1]>1000000000000LL){cout<<"skip "<<n<<" "<<Q<<"\n";return 0;}
  vector<I>A[2];for(int t=0;t<2;t++){A[t].resize(N*N);for(int i=0;i<N;i++)for(int j=0;j<N;j++){W z=W(500000)*g[i*N+j]-W(h[t])*r[i*N+j];if(z<-INF/8||z>INF/8)throw runtime_error("arc weight");A[t][i*N+j]=I(z);}}
  vector<I>d(n*n);vector<vector<int>>left(n),right(n);
  for(int i=0;i<n;i++){left[i].resize(n);iota(left[i].begin(),left[i].end(),0);for(int j=0;j<n;j++)d[i*n+j]=O[i]*F[j]-O[j]*F[i];sort(left[i].begin(),left[i].end(),[&](int j,int k){return d[i*n+j]>d[i*n+k];});right[i]=left[i];reverse(right[i].begin(),right[i].end());}
  // For each task x, min over real-real removal triple, reused between
  // left/right maps. Dummy side boundaries require separate minima.
  vector<array<I,2>>remL(n,{INF,INF}),remR(n,{INF,INF});vector<char>ready(n);
  auto prep=[&](int x){if(ready[x])return;ready[x]=1;
   for(int t=0;t<2;t++){
    const auto& aa=A[t];I core=INF,ml=INF,mr=INF;
    for(int i=0;i<n;i++)if(i!=x){I ax=aa[i*N+x];const I*row=aa.data()+i*N;const I*xx=aa.data()+x*N;
     for(int j=0;j<n;j++)if(j!=x&&j!=i)core=min(core,row[j]-ax-xx[j]);
     ml=min(ml,aa[i*N+n]-ax-aa[x*N+n]);mr=min(mr,aa[n*N+i]-aa[n*N+x]-aa[x*N+i]);
    }
    remL[x][t]=min(core,ml);remR[x][t]=min(core,mr);
   }
  };
  long long incomparable=0,structureL=0,structureR=0,costL=0,costR=0,structureS=0,costS=0,ordL=0,ordR=0,arcS=0;vector<Cert>cert;
  vector<char>M(n);vector<pair<int,int>>arc;
  auto evaluate=[&](int u,int v,char type,W D,array<W,2>&z)->bool{
   if(D>0)return false;
   for(int t=0;t<2;t++){
    const auto&aa=A[t];I x=INF,y=INF;
    for(int k=0;k<N;k++)if(k!=u&&k!=v){
     x=min(x,aa[k*N+u]-aa[k*N+v]);
     y=min(y,aa[v*N+k]-aa[u*N+k]);
    }
    I L;
    if(type=='L'){prep(u);L=x+aa[u*N+v]+remL[u][t];}
    else if(type=='R'){prep(v);L=y+aa[u*N+v]+remR[v][t];}
    else L=x+aa[u*N+v]-aa[v*N+u]+y;
    z[t]=W(B)*L-W(500000)*h[t]*D;if(z[t]<=0)return false;
   }
   return true;
  };
  // Each strict relation independently certified on the SAME base closure,
  // not on a heuristically narrowed domain.
  for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(u!=v&&!base.s[u][v]&&!base.s[v][u]){
   incomparable++;
   bool l=(base.p[u]&~base.p[v]).none()&&lo[u]<=lo[v]&&hi[v]>=hi[u];
   bool rr=(base.s[v]&~base.s[u]).none()&&hi[v]>=hi[u]&&lo[u]<=lo[v];
   for(int w=0;w<n;w++){
    bool possible=w!=u&&w!=v&&!base.s[w][v]&&!base.s[u][w]&&lo[w]<=hi[u]-1&&hi[w]>=lo[v]+1;
    M[w]=possible;if(possible){if(hi[w]<hi[u])l=false;if(lo[w]>lo[v])rr=false;}
   }
   int K=max(0,hi[u]-lo[v]-1);bool got=false;array<W,2>z;
   if(l){structureL++;W D=d[u*n+v];int c=0;for(int w:left[u])if(M[w]&&d[u*n+w]>0&&c<K){D+=d[u*n+w];c++;}
    if(D<=0){costL++;if(evaluate(u,v,'L',D,z)){cert.push_back({u,v,'L',D,{z[0],z[1]}});final.s[u].set(v);ordL++;got=true;}}
   }
   if(!got&&rr){structureR++;W D=d[u*n+v];int c=0;for(int w:right[v])if(M[w]&&d[w*n+v]>0&&c<K){D+=d[w*n+v];c++;}
    if(D<=0){costR++;if(evaluate(u,v,'R',D,z)){cert.push_back({u,v,'R',D,{z[0],z[1]}});final.s[u].set(v);ordR++;got=true;}}
   }
   if(!got){
    // Reverse adjacency v,u at ranks a,a+1. All possible a must also
    // allow u,v at the swapped ranks; no third task shifts.
    int a0=max(lo[v],lo[u]-1),a1=min(hi[v],hi[u]-1);
    if(a0<=a1&&a0>=lo[u]&&a1<=hi[u]&&a0+1>=lo[v]&&a1+1<=hi[v]){
     structureS++;W D=d[u*n+v];if(D<=0){costS++;if(evaluate(u,v,'S',D,z)){cert.push_back({u,v,'S',D,{z[0],z[1]}});arc.emplace_back(v,u);arcS++;}}
    }
   }
  }
  final.close();int P2=final.pairs(),W2=final.width();int arcOnly=0;for(auto[v,u]:arc)arcOnly+=!final.s[u][v];
  double sec=chrono::duration<double>(chrono::steady_clock::now()-start).count();
  cout<<"summary "<<n<<" "<<P0<<" "<<W0<<" "<<P1<<" "<<W1<<" "<<P2<<" "<<W2<<" "<<incomparable<<" "<<structureL<<" "<<costL<<" "<<ordL<<" "<<structureR<<" "<<costR<<" "<<ordR<<" "<<structureS<<" "<<costS<<" "<<arcS<<" "<<arcOnly<<" "<<count(ready.begin(),ready.end(),true)<<" "<<fixed<<setprecision(9)<<sec<<"\n";
  for(auto c:cert)cout<<"cert "<<c.u<<" "<<c.v<<" "<<c.type<<" "<<str(c.cost)<<" "<<str(c.z[0])<<" "<<str(c.z[1])<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 2;}
}
