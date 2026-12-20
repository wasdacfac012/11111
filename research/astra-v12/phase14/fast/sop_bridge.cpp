// Four-cut nonadjacent block exchange ABC -> CBA, preserves all internal arcs.
// Input original instance, argv[1] legal starting permutation; independent diagnostic.
// Integer tangent filter and true fee enforce safe rejection, then compare real scores.
// Wall-time cap is checked coarsely and complete=0 records interruption.
#include <bits/stdc++.h>
using namespace std; using I=long long; using W=__int128_t; using D=long double;
constexpr int CN=500000;
I parseMilli(string s){size_t k=s.find('.');if(k==string::npos)return stoll(s)*1000;string a=s.substr(0,k),b=s.substr(k+1);while(b.size()<3)b+='0';return (a.empty()?0:stoll(a))*1000+stoll(b);}
struct Stat{I c,g,r;};
int n,N; I Q,B,init,K;vector<I>o,f,post; vector<int>G,R,lo,hi;vector<pair<int,int>>edges;vector<int>p;
D score(Stat s){return (Q+s.g)*expl(-(D)s.c/B-(D)s.r/CN)*100/K;}
Stat eval(const vector<int>&s){
 if((int)s.size()!=n)throw runtime_error("length");vector<int>at(n,-1); Stat t{0,0,0};I h=init;
 for(int z=0;z<n;z++){int i=s[z];if(i<0||i>=n||at[i]>=0||z<lo[i]||z>hi[i])throw runtime_error("position");at[i]=z;t.c+=h*f[i]+o[i]*post[i];h+=o[i];if(z){t.g+=G[s[z-1]*N+i];t.r+=R[s[z-1]*N+i];}}
 for(auto [a,b]:edges)if(at[a]>=at[b])throw runtime_error("precedence");if(t.c>B)throw runtime_error("budget");return t;
}
struct Bridge{I c;int g,r,l,m,k,e;};
template<class Fn> bool scan(Fn fn,chrono::steady_clock::time_point deadline,int shortCenter){
 vector<I>op(n+1),fp(n+1);vector<int>at(n);
 for(int k=0;k<n;k++){at[p[k]]=k;op[k+1]=op[k]+o[p[k]];fp[k+1]=fp[k]+f[p[k]];}
 vector<int>rs(N*N,n),ls(N*N,n),cf(N*N,n),ns(N*N,n);
 for(auto [u,v]:edges)ns[at[u]*N+at[v]]=at[v];
 for(int t=0;t<n;t++)for(int m=n-1;m>=0;m--)ns[t*N+m]=min(ns[t*N+m],ns[t*N+m+1]);
 for(int m=0;m<=n;m++)for(int l=m-1;l>=0;l--){rs[l*N+m]=min(rs[(l+1)*N+m],hi[p[l]]-l);cf[l*N+m]=min(cf[(l+1)*N+m],ns[l*N+m]);}
 for(int m=0;m<n;m++)for(int e=m+1;e<=n;e++)ls[m*N+e]=min(ls[m*N+e-1],e-1-lo[p[e-1]]);
 long long steps=0;
 // Sweep central block first. CBA is not an isolated pair of SOP-3 swaps.
 vector<pair<int,int>> center; center.reserve(n*n/2);
 if(shortCenter){for(int d=1;d<n-1&&(shortCenter!=2||d==1);d++)for(int m=1;m+d<n;m++)center.emplace_back(m,m+d);}
 else {for(int m=1;m<n-1;m++)for(int k=m+1;k<n;k++)center.emplace_back(m,k);}
 for(auto [m,k]:center){
  if((++steps&1023)==0&&chrono::steady_clock::now()>deadline)return false;
  int a1=p[m-1],b0=p[m],b1=p[k-1],c0=p[k];I Ob=op[k]-op[m],Fb=fp[k]-fp[m];
  int g0=-G[a1*N+b0]-G[b1*N+c0],r0=-R[a1*N+b0]-R[b1*N+c0];
  for(int l=m-1;l>=0;l--){
   int emax=min({n,cf[l*N+m],cf[m*N+k],m+rs[l*N+m],k+(m-l)+rs[m*N+k]});
   int emin=max(k+1,k+(m-l)-ls[m*N+k]);
   if(emin>emax||ls[k*N+emin]<k-l)continue;
   int a0=p[l],a=l?p[l-1]:n;I Oa=op[m]-op[l],Fa=fp[m]-fp[l],cfix=Ob*Fa-Oa*Fb;
   int dg=g0+G[a*N+c0]-G[a*N+a0]+G[b1*N+a0],dr=r0+R[a*N+c0]-R[a*N+a0]+R[b1*N+a0];
   for(int e=emin;e<=emax;e++){
    if(ls[k*N+e]<k-l)break;int c1=p[e-1],w=e<n?p[e]:n;I Oc=op[e]-op[k],Fc=fp[e]-fp[k];
    Bridge t{cfix+Oc*(Fa+Fb)-(Oa+Ob)*Fc,
    dg+G[c1*N+b0]+G[a1*N+w]-G[c1*N+w],dr+R[c1*N+b0]+R[a1*N+w]-R[c1*N+w],l,m,k,e};fn(t);
   }
  }
 }
 return true;
}
int main(int argc,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);try{
 if(argc<2)throw runtime_error("usage: sop_bridge WITNESS [rounds] [seconds] [center-order 0=lex,1=length,2=one-task-only]");int rounds=argc>2?atoi(argv[2]):1;double sec=argc>3?atof(argv[3]):1.0;int shortCenter=argc>4?atoi(argv[4]):0;
 cin>>n>>init>>B;N=n+1;o.resize(n);f.resize(n);post.resize(n);lo.resize(n);hi.resize(n);Q=0;
 for(int i=0;i<n;i++){string q;cin>>q>>o[i]>>f[i]>>post[i];Q+=parseMilli(q);}
 K=Q+100000LL*(n-1);G.resize(N*N);R.resize(N*N);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){string s;cin>>s;G[i*N+j]=parseMilli(s);}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){string s;cin>>s;R[i*N+j]=parseMilli(s);}
 int m;cin>>m;while(m--){int a,b;cin>>a>>b;edges.emplace_back(a-1,b-1);}for(int i=0;i<n;i++){cin>>lo[i]>>hi[i];--lo[i];--hi[i];}
 ifstream is(argv[1]);int i;while(is>>i)p.push_back(i-1);Stat s=eval(p);if(Q+s.g<=0||K<=0)throw runtime_error("zero objective unsupported");
 cerr<<setprecision(14);
 for(int round=0;round<rounds;round++){
  auto ts=chrono::steady_clock::now();auto deadline=ts+chrono::milliseconds(int(1000*sec));I X=Q+s.g,slack=B-s.c;D orig=score(s),best=orig;Bridge bm{};bool got=false;long long legal=0,positive=0;
  auto add=[&](Bridge a){return Stat{s.c+a.c,s.g+a.g,s.r+a.r};};
  bool complete=scan([&](Bridge a){legal++;if(a.c>slack)return;
   W t=(W)CN*B*a.g-(W)X*((W)CN*a.c+(W)B*a.r);if(t<=0)return;positive++;
   D z=score(add(a));if(z>best){best=z;bm=a;got=true;}},deadline,shortCenter);
  Stat pred=s;if(got){pred=add(bm);vector<int> t;for(int k:{0,1,2}){int a=k==0?bm.k:k==1?bm.m:bm.l,b=k==0?bm.e:k==1?bm.k:bm.m;t.insert(t.end(),p.begin()+a,p.begin()+b);}copy(t.begin(),t.end(),p.begin()+bm.l);}
  Stat ss=eval(p);if(ss.g!=pred.g||ss.r!=pred.r||ss.c!=pred.c)throw runtime_error("delta mismatch");
  cerr<<"round "<<round<<" original "<<orig<<" best "<<score(ss)<<" swaps "<<legal<<" positive "<<positive<<" complete "<<complete<<" domain "<<(shortCenter==2?"singleton-center":"all")<<" sec "<<chrono::duration<D>(chrono::steady_clock::now()-ts).count()<<"\n";
  s=ss;if(!got)break;
 }
 for(int i:p)cout<<i+1<<" ";cout<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 2;}}
