// Exact additive paired disjoint path-preserving 3-exchange.
// Input original instance; argv[1] legal starting permutation. Independent diagnostic, not standalone solver.
// A strict integer tangent filter removes only provably non-improving pairs.
// Floating-point Li Chao comparisons are heuristic numerically; final scores and legality rechecked.
#include <bits/stdc++.h>
using namespace std; using I=long long; using W=__int128_t; using D=long double;
constexpr int CN=500000, MC=1000000, NC=4000000;
I parseMilli(string s){size_t k=s.find('.');if(k==string::npos)return stoll(s)*1000;string a=s.substr(0,k),b=s.substr(k+1);while(b.size()<3)b+='0';return (a.empty()?0:stoll(a))*1000+stoll(b);}
struct Move{I c; int g,r; short l,m,e;};
struct Stat{I c,g,r;};
int n,N; I Q,B,init,K;vector<I>o,f,post; vector<int>G,R,lo,hi;vector<pair<int,int>>edges;vector<int>p;
D score(Stat s){return (Q+s.g)*expl(-(D)s.c/B-(D)s.r/CN)*100/K;}
Stat eval(const vector<int>&s){
 if((int)s.size()!=n)throw runtime_error("length");vector<int>at(n,-1); Stat t{0,0,0};I h=init;
 for(int z=0;z<n;z++){int i=s[z];if(i<0||i>=n||at[i]>=0||z<lo[i]||z>hi[i])throw runtime_error("position");at[i]=z;t.c+=h*f[i]+o[i]*post[i];h+=o[i];if(z){t.g+=G[s[z-1]*N+i];t.r+=R[s[z-1]*N+i];}}
 for(auto [a,b]:edges)if(at[a]>=at[b])throw runtime_error("precedence");if(t.c>B)throw runtime_error("budget");return t;
}
W tanVal(Move a,I X){return (W)CN*B*a.g-(W)X*((W)CN*a.c+(W)B*a.r);}
Stat add(Stat s,Move a){return {s.c+a.c,s.g+a.g,s.r+a.r};}
template<class Fn> void scan(Fn fn){
 vector<I>op(n+1),fp(n+1);vector<int>at(n);
 for(int k=0;k<n;k++){at[p[k]]=k;op[k+1]=op[k]+o[p[k]];fp[k+1]=fp[k]+f[p[k]];}
 vector<int>rs(N*N,n),ls(N*N,n),cf(N*N,n),ns(N*N,n);
 for(auto [u,v]:edges)ns[at[u]*N+at[v]]=at[v];
 for(int t=0;t<n;t++)for(int m=n-1;m>=0;m--)ns[t*N+m]=min(ns[t*N+m],ns[t*N+m+1]);
 for(int m=0;m<=n;m++)for(int l=m-1;l>=0;l--){rs[l*N+m]=min(rs[(l+1)*N+m],hi[p[l]]-l);cf[l*N+m]=min(cf[(l+1)*N+m],ns[l*N+m]);}
 for(int m=0;m<n;m++)for(int e=m+1;e<=n;e++)ls[m*N+e]=min(ls[m*N+e-1],e-1-lo[p[e-1]]);
 for(int l=0;l<n;l++){const int a=l?p[l-1]:n,b=p[l];for(int m=l+1;m<n;m++){
  int emax=min({n,cf[l*N+m],m+rs[l*N+m]}),c=p[m-1],d=p[m];I Oa=op[m]-op[l],Fa=fp[m]-fp[l];
  int dg=G[a*N+d]-G[a*N+b]-G[c*N+d],dr=R[a*N+d]-R[a*N+b]-R[c*N+d];
  for(int e=m+1;e<=emax;e++){if(ls[m*N+e]<m-l)break;int v=p[e-1],w=e<n?p[e]:n;
   Move t{(op[e]-op[m])*Fa-Oa*(fp[e]-fp[m]),
    dg+G[v*N+b]+G[c*N+w]-G[v*N+w],dr+R[v*N+b]+R[c*N+w]-R[v*N+w],(short)l,(short)m,(short)e};fn(t);
  }
 }}
}
struct Tree{
 struct Node{int id,left=0,right=0;};vector<Node>v{{-1,0,0}};const vector<Move>&a;vector<D>s;bool cap=false;I l,r;
 Tree(const vector<Move>&a,I l,I r):a(a),l(l),r(r){s.resize(a.size());for(int i=0;i<(int)a.size();i++)s[i]=expl(-(D)a[i].c/B-(D)a[i].r/CN);v.reserve(min<size_t>(NC+1,1+8*a.size()));}
 D val(int id,I x)const{return id<0?-numeric_limits<D>::infinity():s[id]*(x+a[id].g);}
 int ins(int node,int id,I L,I R){if(!node){if(v.size()>NC){cap=true;return 0;}v.push_back({id});return (int)v.size()-1;}
  I m=L+(R-L)/2;bool lef=val(id,L)>val(v[node].id,L),mid=val(id,m)>val(v[node].id,m);
  if(mid)swap(id,v[node].id);if(L==R)return node;
  if(lef!=mid){int z=ins(v[node].left,id,L,m);v[node].left=z;}else{int z=ins(v[node].right,id,m+1,R);v[node].right=z;}return node;
 }
 int qry(int node,I x)const{int best=-1;I L=l,R=r;while(node){int id=v[node].id;if(val(id,x)>val(best,x))best=id;if(L==R)break;I m=L+(R-L)/2;if(x<=m){node=v[node].left;R=m;}else{node=v[node].right;L=m+1;}}return best;}
};
int main(int argc,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);try{
 if(argc<2)throw runtime_error("usage: sop_pairs WITNESS [rounds]");int rounds=argc>2?atoi(argv[2]):1;
 cin>>n>>init>>B;N=n+1;o.resize(n);f.resize(n);post.resize(n);lo.resize(n);hi.resize(n);Q=0;
 for(int i=0;i<n;i++){string q;cin>>q>>o[i]>>f[i]>>post[i];Q+=parseMilli(q);}
 K=Q+100000LL*(n-1);G.resize(N*N);R.resize(N*N);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){string s;cin>>s;G[i*N+j]=parseMilli(s);}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){string s;cin>>s;R[i*N+j]=parseMilli(s);}
 int m;cin>>m;while(m--){int a,b;cin>>a>>b;edges.emplace_back(a-1,b-1);}for(int i=0;i<n;i++){cin>>lo[i]>>hi[i];--lo[i];--hi[i];}
 ifstream is(argv[1]);int i;while(is>>i)p.push_back(i-1);Stat s=eval(p);if(Q+s.g<=0||K<=0)throw runtime_error("zero objective unsupported");
 cerr<<setprecision(14);
 for(int round=0;round<rounds;round++){
  auto ts=chrono::steady_clock::now();I X=Q+s.g,slack=B-s.c,minc=0;W maxT=0;D orig=score(s),single=orig,best=orig;Move sm{},bm1{},bm2{};int kind=0;long long feasible=0,filtered=0;
  scan([&](Move a){feasible++;minc=min(minc,a.c);W t=tanVal(a,X);maxT=max(maxT,t);if(t>0&&a.c<=slack){D z=score(add(s,a));if(z>single){single=z;sm=a;}}});
  best=single;if(single>orig){kind=1;bm1=sm;}
  vector<Move>v;bool cap=false;int nodes=0;long long queries=0;
  if(maxT>0){
   // maxT and minc may include incompatible moves: relaxation safe.
   scan([&](Move a){if(tanVal(a,X)<=-maxT||a.c>slack-minc)return;filtered++;if(v.size()>=MC){cap=true;return;}v.push_back(a);});
   if(!v.empty()){
    vector<int>st(v.size()),en(v.size()),root;vector<I>cost;I L=LLONG_MAX,U=LLONG_MIN;
    for(int j=0;j<(int)v.size();j++){cost.push_back(v[j].c);L=min(L,X+v[j].g);U=max(U,X+v[j].g);st[j]=en[j]=j;}
    sort(cost.begin(),cost.end());cost.erase(unique(cost.begin(),cost.end()),cost.end());root.resize(cost.size()+1);
    sort(en.begin(),en.end(),[&](int i,int j){return v[i].e<v[j].e;}); // st remains sorted by l
    Tree t(v,L,U);int k=0;
    for(int j:st){Move a=v[j];while(k<(int)v.size()&&v[en[k]].e<a.l){
      int i=en[k++];int h=lower_bound(cost.begin(),cost.end(),v[i].c)-cost.begin()+1;
      for(;h<(int)root.size();h+=h&-h)root[h]=t.ins(root[h],i,L,U);
     }
     int h=upper_bound(cost.begin(),cost.end(),slack-a.c)-cost.begin(),b=-1;I x=X+a.g;
     for(;h>0;h-=h&-h){int z=t.qry(root[h],x);if(t.val(z,x)>t.val(b,x))b=z;}
     if(b>=0){queries++;D z=score(add(add(s,a),v[b]));if(z>best){best=z;kind=2;bm1=v[b];bm2=a;}}
    }
    cap|=t.cap;nodes=t.v.size()-1;
   }
  }
  Stat pred=s;if(kind){pred=add(pred,bm1);rotate(p.begin()+bm1.l,p.begin()+bm1.m,p.begin()+bm1.e);if(kind==2){pred=add(pred,bm2);rotate(p.begin()+bm2.l,p.begin()+bm2.m,p.begin()+bm2.e);}}
  Stat ss=eval(p);if(ss.g!=pred.g||ss.r!=pred.r||ss.c!=pred.c)throw runtime_error("delta mismatch");
  cerr<<"round "<<round<<" original "<<orig<<" single "<<single<<" best "<<score(ss)<<" kind "<<kind<<" swaps "<<feasible<<" filtered "<<filtered<<" nodes "<<nodes<<" queries "<<queries<<" cap "<<cap<<" sec "<<chrono::duration<D>(chrono::steady_clock::now()-ts).count()<<"\n";
  s=ss;if(!kind)break;
 }
 for(int i:p)cout<<i+1<<" ";cout<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 2;}}
