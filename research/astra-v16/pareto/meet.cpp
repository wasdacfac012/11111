// Exact bidirectional active-window DP with a budget-ordered affine join.
// Standalone C++17, GNU __int128. Read one Astra instance. Failure != proof.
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
 sort(list.begin(),list.end(),[](int x,int y){return lo[x]<lo[y];});
 vector<int> used;
 for(int i:list){
    int z=0;while(z<int(used.size())&&used[z]>=lo[i])z++;
    if(z==int(used.size()))used.push_back(0);
    if(z>=64)throw runtime_error("active width >64");
    bit[i]=U(1)<<z;used[z]=hi[i];width=max(width,z+1);
 }
}
struct Key{U m;int last;
 bool operator==(const Key&b)const{return b.m==m&&last==b.last;}};
struct Hash{size_t operator()(Key k)const{
 U v=k.m+U(k.last+1)*0x9e3779b97f4a7c15ULL;v=(v^(v>>30))*0xbf58476d1ce4e5b9ULL;return v^(v>>27);}};
struct State{L fees=0;vector<Lab> z;};
using Layer=unordered_map<Key,State,Hash>;
// Unconstrained scalar pass over every legal state. Called only when the
// bill is redundant. Retain one exact integer maximizer per state.
struct Entry{L fees;Lab lab;};
using Slice=unordered_map<Key,Entry,Hash>;
I scalar(const Lab&x,int H){return K*(Q+x.x)-I(H)*penalty(x);}
long long scalarWork=0,maxSlice=0;
int Hstar=0,Xlow=0,Xhigh=0;
long long focusCut=0;
pair<Lab,vector<int>> profile(int h){
 Slice layer,next;layer[{0,n}]={0,{C0,0,0,-1}};
 path.clear();
 for(int t=0;t<n;t++){
    guard();
    struct Possible{int j;U need;};
    vector<Possible> can;
    U expire=0;
    for(int j=0;j<n;j++)if(lo[j]<=t&&t<=hi[j]){
        U need=0;
        for(int i:pre[j])if(hi[i]>=t)need|=bit[i];
        if(hi[j]==t)expire|=bit[j];
        can.push_back({j,need});
    }
    for(auto&[key,v]:layer){
      for(auto [j,need]:can){
        U bitj=bit[j],now=key.m|bitj;
        if((key.m&bitj)||(need&~key.m)||(expire&~now))continue;
        L more=L(a[j])*(sumB-v.fees-b[j]);
        auto q=v.lab;
        if(q.c+more>B)continue;
        if((++scalarWork&4095)==0)guard();
        if(next.size()>250000)throw runtime_error("profile layer cap");
        Lab x{q.c+more,q.x+g[key.last][j],q.t+r[key.last][j],q.k};
        auto [it,fresh]=next.try_emplace({now&~expire,j},Entry{v.fees+b[j],x});
        if(!fresh&&scalar(x,h)>scalar(it->second.lab,h))it->second.lab=x;
      }
    }
    layer.clear();layer.swap(next);
    maxSlice=max(maxSlice,L(layer.size()));
    if(path.size()+layer.size()>5000000)throw runtime_error("profile trace cap");
    for(auto &[key,v]:layer){
       auto&p=v.lab;
       path.push_back({p.k,key.last});p.k=int(path.size())-1;
    }
 }
 if(layer.empty())throw runtime_error("infeasible");
 Lab best=layer.begin()->second.lab;
 for(auto &it:layer)if(scalar(it.second.lab,h)>scalar(best,h))best=it.second.lab;
 vector<int> p;
 for(int k=best.k;k>=0;k=path[k].parent)p.push_back(path[k].x);
 reverse(p.begin(),p.end());path.clear();
 return {best,p};
}
// Any optimizer must have final X in [Xlow,Xhigh]. The added gain S=X-Q-G_p
// need not be available to every label or span the whole suffix domain.
bool concentrate(){
 auto [ref,route]=profile(Q+65000*(n-1));
 int h=Q+ref.x;if(!h)return false;
 auto result=profile(h);
 I gap=scalar(result.first,h)-scalar(ref,h);
 if(gap<0)throw logic_error("incorrect scalar optimum");
 Hstar=h;
 auto possible=[&](int x){return I(2)*max(x,h)*gap>=K*(x-h)*(x-h);};
 int l=1,r=h;while(l<r){int m=l+(r-l)/2;if(possible(m))r=m;else l=m+1;}
 Xlow=l;
 l=h;r=Q+100000*(n-1);while(l<r){int m=l+(r-l+1)/2;if(possible(m))l=m;else r=m-1;}
 Xhigh=l;
 if(!gap){
   for(int i=0;i<n;i++)cout<<route[i]+1<<(i==n-1?'\n':' ');
   cerr<<"exact=1 mode=support score="<<setprecision(14)<<100.L*(Q+ref.x)/(Q+100000.L*(n-1))*expl(-1.L*ref.c/B-ref.t/500000.L)<<" price="<<ref.c;
   return true;
 }
 return false;
}

// z sorted by bill. At both extremal completion gains a single earlier label
// must win. Dynamic prefix max on the second endpoint after sorting by first.
void reduce(vector<Lab>&z,int d){
 int k=z.size();if(k<2)return;
 int R=100000*(n-d);
 if(Hstar&&k>1){
    int peak=0;
    for(int i=1;i<k;i++)if(scalar(z[i],Hstar)>scalar(z[peak],Hstar))peak=i;
    swap(z[peak],z[0]);
    int t=1;
    for(int i=1;i<k;i++){
      int lb=max(0,Xlow-Q-z[i].x),ub=min(R,Xhigh-Q-z[i].x);
      if(lb>ub||compare(z[0],z[i],z[0].x>=z[i].x?ub:lb)>=0)++focusCut;
      else z[t++]=z[i];
    }
    z.resize(t);k=t;if(k<2)return;
 }
 auto cmpX=[&](const Lab&x,const Lab&y){if(x.c!=y.c)return x.c<y.c;
   int q=compare(x,y);return q?q>0:compare(x,y,R)>0;};
 if(loose){
    sort(z.begin(),z.end(),[&](const Lab&x,const Lab&y){
      int q=compare(x,y);return q?q>0:compare(x,y,R)>0;
    });
    int w=1;
    for(int i=1;i<k;i++)if(compare(z[i],z[w-1],R)>0)z[w++]=z[i];
    z.resize(w);pruned+=k-w;
    sort(z.begin(),z.end(),cmpX);return;
 }
 sort(z.begin(),z.end(),cmpX);
 vector<int> order(k),rk(k),fen(k+1,-1);
 iota(order.begin(),order.end(),0);
 sort(order.begin(),order.end(),[&](int i,int j){int q=compare(z[i],z[j]);return q?q>0:i<j;});
 for(int i=0;i<k;i++)rk[order[i]]=i+1;
 int w=0;
 for(int i=0;i<k;i++){
   bool lose=false;
   for(int j=rk[i];j;j-=j&-j)if(fen[j]>=0&&compare(z[fen[j]],z[i],R)>=0){lose=true;break;}
   if(lose){++pruned;continue;}
   z[w]=z[i];
   for(int j=rk[i];j<=k;j+=j&-j)if(fen[j]<0||compare(z[fen[j]],z[w],R)<0)fen[j]=w;
   w++;
 }
 z.resize(w);
}
Layer side(int len,bool back){
 Layer layer,next;layer[{0,n}].z.push_back({back?0:C0,0,0,-1});
 for(int d=0;d<len;d++){
    guard();
    int t=back?n-1-d:d;
    struct Possible{int j;U need;};
    vector<Possible> can;
    U expire=0;
    for(int j=0;j<n;j++)if(lo[j]<=t&&t<=hi[j]){
        U need=0;
        for(int i:(back?post[j]:pre[j]))if(back?lo[i]<=t:hi[i]>=t)need|=bit[i];
        if((back?lo[j]:hi[j])==t)expire|=bit[j];
        can.push_back({j,need});
    }
    int cnt=0;
    for(auto&[key,v]:layer){
      for(auto [j,need]:can){
        U bitj=bit[j],now=key.m|bitj;
        if((key.m&bitj)||(need&~key.m)||(expire&~now))continue;
        int u=back?j:key.last,h=back?key.last:j;
        L more=L(a[j])*(back?v.fees:sumB-v.fees-b[j]);
        if(v.z[0].c+more>B)continue;
        auto &dst=next[{now&~expire,j}];
        dst.fees=v.fees+b[j];
        for(auto p:v.z){
          if(p.c+more>B)break;
          if((++tried&4095)==0)guard();
          if(++cnt>1300000||next.size()>250000)throw runtime_error("layer cap");
          dst.z.push_back({p.c+more,p.x+g[u][h],p.t+r[u][h],p.k});
        }
      }
    }
    layer.clear();layer.swap(next);
    for(auto &[key,v]:layer){
       reduce(v.z,d+1);held+=v.z.size();
       for(auto &p:v.z){
         if(path.size()>=5000000)throw runtime_error("trace cap");
         path.push_back({p.k,key.last});p.k=int(path.size())-1;
       }
    }
 }
 return layer;
}
// Query x = right gain + bridge gain. Prefix lines are inserted in
// nondecreasing bill order as the available budget grows.
struct Envelope{
 const vector<Lab>&z;
 struct Node{int e,left=-1,right=-1;};
 vector<Node> h;
 int push(int id,int j,int l=0,int r=50000000){
   if(id<0){h.push_back({j});return int(h.size())-1;}
   int m=(l+r)/2;
   if(compare(z[j],z[h[id].e],m)>0)swap(j,h[id].e);
   if(l==r)return id;
   if(compare(z[j],z[h[id].e],l)>0)h[id].left=push(h[id].left,j,l,m);
   else if(compare(z[j],z[h[id].e],r)>0)h[id].right=push(h[id].right,j,m+1,r);
   return id;
 }
 int ask(int x)const{
   int j=-1;
   for(int l=0,r=50000000,id=h.empty()?-1:0;id>=0;){
      auto p=h[id];if(j<0||compare(z[p.e],z[j],x)>0)j=p.e;
      int m=(l+r)/2;if(x<=m)r=m,id=p.left;else l=m+1,id=p.right;
   }
   return j;
 }
};
vector<int> trace(int k){vector<int> p;for(;k>=0;k=path[k].parent)p.push_back(path[k].x);return p;}
void solve(int cut){
 auto f=side(cut,false),s=side(n-cut,true);
 U mask=0;for(int j=0;j<n;j++)if(lo[j]<cut&&hi[j]>=cut)mask|=bit[j];
 Lab best{};int l=-1,h=-1;
 for(auto&[key,v]:f){
   int u=key.last;
   for(int j=0;j<n;j++)if(lo[j]<=cut&&hi[j]>=cut){
      auto it=s.find({mask^key.m,j});if(it==s.end())continue;
      auto &z=it->second.z;
      joinPairs+=L(v.z.size())*z.size();
      Envelope tree{v.z,{}};int p=0;
      for(auto q=z.rbegin();q!=z.rend();++q){
        if((++queries&4095)==0)guard();
        while(p<int(v.z.size())&&v.z[p].c+q->c<=B){tree.push(p?0:-1,p);p++;}
        int y=q->x+g[u][j],w=tree.ask(y);if(w<0)continue;
        if(audit)for(int k=0;k<p;k++)if(compare(v.z[k],v.z[w],y)>0)throw logic_error("join mismatch");
        auto a=v.z[w];Lab m{a.c+q->c,a.x+y,a.t+q->t+r[u][j],-1};
        if(l<0||compare(m,best)>0)best=m,l=a.k,h=q->k;
      }
   }
 }
 if(l<0)throw runtime_error("infeasible");
 auto a=trace(l),b=trace(h);reverse(a.begin(),a.end());a.insert(a.end(),b.begin(),b.end());
 if(int(a.size())!=n)throw logic_error("trace length");
 for(int i=0;i<n;i++)cout<<a[i]+1<<(i==n-1?'\n':' ');
 cerr<<"exact=1 mode=meet score="<<setprecision(14)<<100.L*(Q+best.x)/(Q+100000.L*(n-1))*expl(-1.L*best.c/B-best.t/500000.L)<<" price="<<best.c;
}
int main(int argc,char**argv){
 int code=0;
 try{
   ios::sync_with_stdio(false);cin.tie(nullptr);read();
   if(argc>1)deadline=stod(argv[1]);
   audit=argc>2;
   if(!loose||argc>3||!concentrate())solve(n/2);
 }catch(const exception&e){cerr<<"exact=0 reason="<<quoted(e.what());code=2;}
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<" n="<<n<<" active="<<width<<" loose="<<loose<<" expanded="<<tried<<" dropped="<<pruned<<" kept="<<held<<" profile="<<scalarWork<<" peakSlice="<<maxSlice<<" low="<<Xlow<<" high="<<Xhigh<<" filter="<<focusCut<<" pairs="<<joinPairs<<" queries="<<queries<<" checks="<<comps<<" series="<<series<<" seconds="<<sec()<<" rss="<<ru.ru_maxrss<<'\n';
 return code;
}
