// Standalone rectangular skeleton matching study. Input and exact replay from user-supplied AstraJoint.cpp.
#include <bits/stdc++.h>
using namespace std;
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline const auto start=Clock::now();
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
struct Link {
 int gain=0,risk=0;
 Link operator+(Link b)const{return {gain+b.gain,risk+b.risk};}
 Link operator-(Link b)const{return {gain-b.gain,risk-b.risk};}
};
struct Load {
 I64 tok=0,fee=0;
 Load operator+(Load b)const{return {tok+b.tok,fee+b.fee};}
 Load operator-(Load b)const{return {tok-b.tok,fee-b.fee};}
};
inline I64 flip(Load a,Load b){return b.tok*a.fee-a.tok*b.fee;}
inline int n,Q,Lo[Max],Hi[Max],edges;
inline I64 capB,fixedBill;
inline double invB;
inline Link arc[Max][Max];
inline Load job[Max];
inline Seq pre[Max],post[Max],topo;
inline bitset<Max> preds[Max],succs[Max];
inline bool flat=true,freeRun=true;

struct Sol {
 I64 bill=INF;
 Link arcs;
};
inline Sol eval(const Seq&p) {
 if(int(p.size())!=n)return {};
 bitset<Max> seen;
 Sol a{fixedBill,{}};
 I64 tokens=0;
 int prior=n;
 for(int i=0;i<n;i++) {
    int u=p[i];
    if(u<0||u>=n||seen.test(u)||i<Lo[u]||i>Hi[u]||(preds[u]&~seen).any())return {};
    a.bill+=tokens*job[u].fee;tokens+=job[u].tok;
    a.arcs=a.arcs+arc[prior][u];prior=u;seen.set(u);
 }
 return a;
}
// Task data have nonnegative fixed point fields with at most 3 decimal places.
struct AstraTextReader {
 unsigned char buf[65536];
 size_t cursor=0,available=0;
 int get(){
    if(cursor==available){
        available=fread(buf,1,sizeof(buf),stdin);cursor=0;
        if(!available)return EOF;
    }
    return buf[cursor++];
 }
 static bool space(int c){return c==' ' || (c>=9&&c<=13);}
 static bool digit(int c){return c>='0'&&c<='9';}
 int first(){
    int c=get();while(space(c))c=get();
    return c;
 }
 // Call only after the last expected token.
 bool finish(){return first()==EOF && !ferror(stdin);}
 // Parse a complete whitespace-delimited field. Check the bound BEFORE each
 // multiply, and narrow only after validating the exact (scaled) value.
 template<class T>
 bool number(T& out,I64 lo,I64 hi,bool scaled=false,bool orderId=false){
    int c=first();
    const I64 cap=scaled?hi/1000:hi;
    I64 value=0;
    int remaining=10;
    bool seen=false;
    while(digit(c)){
        if(orderId&&remaining--==0)return false;
        int d=c-'0';
        if(value>cap/10||(value==cap/10&&d>cap%10))return false;
        value=value*10+d;seen=true;c=get();
    }
    if(scaled){
        value*=1000;
        if(c=='.'){
            int factor=100;
            for(c=get();digit(c);c=get()){
                if(!factor)return false;
                value+=factor*(c-'0');factor/=10;seen=true;
            }
        }
    }
    if(!seen||(!space(c)&&c!=EOF)||value<lo||value>hi)return false;
    out=static_cast<T>(value);
    return true;
 }
 bool load(){
    I64 initial;
    if(!number(n,1,Max-1)||!number(initial,1,200000)||
       !number(capB,1,1000000000000000LL))return false;
    invB=1./capB;
    for(int u=0;u<n;u++){
        int quality;
        I64 outputPrice;
        if(!number(quality,0,100000,true)||!number(job[u].tok,0,50000)||
           !number(job[u].fee,1,10000)||!number(outputPrice,1,10000))return false;
        Q+=quality;
        fixedBill+=job[u].fee*initial+job[u].tok*outputPrice;
        flat&=flip(job[u],job[0])==0;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].gain,0,100000,true))return false;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].risk,0,1000,true))return false;
    }
    if(!number(edges,0,5000))return false;
    freeRun=edges==0;
    for(int i=0;i<edges;++i){
       int x,y;
       if(!number(x,1,n)||!number(y,1,n)||x==y)return false;
       --x;--y;
       if(preds[y].test(x))return false;
       preds[y].set(x);
       pre[y].push_back(x);post[x].push_back(y);
    }
    int deg[Max];
    for(int u=0;u<n;u++){
       if(!number(Lo[u],1,n)||!number(Hi[u],Lo[u],n))return false;
       --Lo[u];--Hi[u];
       freeRun&=Lo[u]==0&&Hi[u]==n-1;
       deg[u]=pre[u].size();if(!deg[u])topo.push_back(u);
    }
    for(int i=0;i<n;i++){
       if(i>=int(topo.size()))return false;
       int u=topo[i];
       Lo[u]=max(Lo[u],int(preds[u].count()));
       for(int v:post[u]){
         preds[v]|=preds[u];preds[v].set(u);Lo[v]=max(Lo[v],Lo[u]+1);
         if(!--deg[v])topo.push_back(v);
       }
    }
    for(auto it=topo.rbegin();it!=topo.rend();++it){
       int u=*it;Hi[u]=min(Hi[u],n-1-int(succs[u].count()));
       if(Lo[u]>Hi[u])return false;
       for(int v:pre[u]){succs[v]|=succs[u];succs[v].set(u);Hi[v]=min(Hi[v],Hi[u]-1);}
    }
    return true;
 }
};
}
namespace skeleton{
using namespace routing;
using LL=long long;
using II=__int128_t;
struct Block{
 int a,b,l,r,s;
 Load load;
};
struct D{
 int m=0,k=0,S=0;
 int f[Max+2],id[Max],fp[Max];
 Block h[Max];
 Load ini[Max];
 LL base;
 Link edgeSum;
 int cur[Max],owner[Max];
 int loops=0,matches=0,valid=0,gains=0,moved=0;
 mt19937_64 gen{12345};
 void cut(const Seq&p,const vector<pair<int,int>>&seg){
   // indices [a,b), pairwise separated by at least one fixed task
   m=k=0; S=0;
   fill_n(id,n,-1);
   f[0]=n;
   for(int a=0;a<n;){
     if(k<(int)seg.size() && a==seg[k].first){
       int b=seg[k].second;
       auto&x=h[k];x={a,b,-1000,1000,m,{}};
       for(int t=a;t<b;++t){
         int u=p[t]; id[u]=k;
         x.load=x.load+job[u];
         x.l=max(x.l,Lo[u]-t+a);
         x.r=min(x.r,Hi[u]-t+a);
       }
       S+=b-a;a=b;k++;
     }else{fp[p[a]]=m;f[++m]=p[a++];}
   }
   f[m+1]=n; ini[0]={};
   for(int s=1;s<=m;++s)ini[s]=ini[s-1]+job[f[s]];
   for(int i=0;i<k;++i){
     auto&x=h[i];
     L[i]=x.l;R[i]=x.r;
     x.l=max(0,x.l-(S-(x.b-x.a)));
     x.r=min(m,x.r);
     for(int t=x.a;t<x.b;++t){
       int u=p[t];
       for(int v:pre[u])if(id[v]<0)x.l=max(x.l,fp[v]+1);
       for(int v:post[u])if(id[v]<0)x.r=min(x.r,fp[v]);
     }
     assert(x.l<=x.s&&x.s<=x.r);
   }
 }
 void reference(const Seq&p){
   edgeSum={}; base=fixedBill;
   for(int s=0;s<=m;++s){
      edgeSum=edgeSum+arc[f[s]][f[s+1]];
      base+=ini[s].tok*job[f[s+1]].fee;
   }
   for(int i=0;i<k;++i){
     auto&x=h[i];LL len=0;
     for(int t=x.a;t<x.b;++t){
       if(t>x.a)edgeSum=edgeSum+arc[p[t-1]][p[t]];
       base+=len*job[p[t]].fee;len+=job[p[t]].tok;
     }
   }
 }
 Link touch(const Seq&p,int i,int s){
   return arc[f[s]][p[h[i].a]]+arc[p[h[i].b-1]][f[s+1]]-arc[f[s]][f[s+1]];
 }
 LL fixed(int i,int s){
   return ini[s].tok*h[i].load.fee+(ini[m].fee-ini[s].fee)*h[i].load.tok;
 }
 LL cross(int i,int j){return h[i].load.tok*h[j].load.fee;}
 LL lower(int i,int s){
   LL ret=0;
   for(int j=0;j<k;++j)if(i!=j)
       ret+= h[j].r<=s ? cross(j,i) : h[j].l>=s ? cross(i,j):min(cross(i,j),cross(j,i));
   return ret;
 }
 // No assertion of feasibility for an arbitrary matching.
 Seq restore(const Seq&p,const int*col){
   fill_n(owner,m+1,-1);
   for(int i=0;i<k;++i){
     if(col[i]<0||col[i]>m||owner[col[i]]>=0)return {};
     owner[col[i]]=i;
   }
   Seq z;z.reserve(n);
   for(int j=0;j<=m;++j){
     int i=owner[j];
     if(i!=-1)z.insert(z.end(),p.begin()+h[i].a,p.begin()+h[i].b);
     if(j<m)z.push_back(f[j+1]);
   }
   return z;
 }
 template<class X>
 void match(X (*w)[Max+1],X inf,int*to,X*uu=nullptr,X*vv=nullptr){
    X u[Max+1]{},v[Max+1]{},cost[Max+1];
    int parent[Max+1],who[Max+1];
    bool seen[Max+1];
    fill_n(who,m+2,-1);
    for(int i=0;i<k;++i){
      int s=m+1;who[s]=i;
      fill_n(cost,m+1,inf);fill_n(seen,m+2,false);
      do{
        seen[s]=true;int x=who[s],q=-1;
        for(int t=h[x].l;t<=h[x].r;++t)if(!seen[t]&&w[x][t]!=inf){
          X d=w[x][t]-u[x]-v[t];
          if(cost[t]>d)cost[t]=d,parent[t]=s;
        }
        X b=inf;
        for(int t=0;t<=m;++t)if(!seen[t]&&cost[t]<b)b=cost[t],q=t;
        if(q<0)throw logic_error("matching");
        for(int t=0;t<=m+1;++t)if(seen[t]){
          u[who[t]]+=b;v[t]-=b;
        }else if(cost[t]!=inf)cost[t]-=b;
        s=q;
      }while(who[s]>=0);
      while(s<=m){int t=parent[s];who[s]=who[t];s=t;}
    }
    if(uu)copy_n(u,k,uu); if(vv)copy_n(v,m+1,vv);
    for(int s=0;s<=m;++s)if(who[s]>=0)to[who[s]]=s;
 }
 double w[Max][Max+1];
 long double score(Sol v){
    if(v.bill>capB)return -1;
    if(n==1&&!Q)return 100*expl(-(long double)v.bill/capB);
    return 100.L*(Q+v.arcs.gain)/(Q+100000LL*(n-1))*expl(-(long double)v.bill/capB-(long double)v.arcs.risk/500000);
 }
 void trial(Seq&p,Sol&v,const vector<pair<int,int>>&seg){
   cut(p,seg);if(!k)return;
   int to[Max];double H=max(1,Q+v.arcs.gain);
   double mu=double(v.bill)/capB>.9998?1+gen()%22:1;
   for(int i=0;i<k;++i){
     LL before=0,after=0;int a=0;
     for(int j=0;j<k;++j)if(i!=j)after+=cross(i,j);
     for(int s=h[i].l;s<=h[i].r;++s){
       while(a<k&&h[a].s<s){
         if(a!=i)before+=cross(a,i),after-=cross(i,a);
         ++a;
       }
       Link t=touch(p,i,s);
       double bill=fixed(i,s)+before+after;
       if(a<k&&h[a].s==s&&a!=i)bill+=.5*(cross(a,i)-cross(i,a));
       w[i][s]=-(t.gain-H*t.risk/500000.)+mu*H/capB*bill;
     }
   }
   match(w,1e100,to);loops++;
   int next[Max],prev[Max],seen[Max]{};
   fill_n(owner,m+1,-1);
   for(int i=0;i<k;++i)owner[h[i].s]=i,prev[i]=-1,cur[i]=h[i].s;
   int ct=0;
   for(int i=0;i<k;++i){
      next[i]=owner[to[i]];
      if(next[i]>=0)prev[next[i]]=i;
      ct+=next[i]!=i;
   }
   if(!ct)return;
   matches++;
   Seq best=p;Sol bestV=v;
   auto offer=[&](int *col){
      Seq q=restore(p,col);
      Sol t=eval(q);
      if(t.bill<=capB){
        valid++;
        if(score(t)>score(bestV)+1.e-13L){bestV=t;best=move(q);return true;}
      }
      return false;
   };
   offer(to);
   for(int pass=0;pass<2;++pass)for(int i=0;i<k;++i)
     if(!seen[i]&&next[i]!=i&&(pass||prev[i]<0)){
       int j=i;
       do{cur[j]=to[j];seen[j]=1;j=next[j];}while(j!=-1&&j!=i);
       if(!offer(cur)){
         j=i;do{cur[j]=h[j].s;j=next[j];}while(j!=-1&&j!=i);
       }
     }
   if(p!=best){gains++;for(int i=0;i<n;++i)moved+=best[i]!=p[i];p=move(best);v=bestV;}
 }
 // Exact restricted-domain matching with positional knapsack.
 static constexpr II big=II(1)<<111;
 II cost[Max][Max+1],off=0;
 int L[Max],R[Max],H=0;
 struct Mat{
    II u[Max+1],v[Max+1],val;
    int to[Max],r[Max],l[Max];
 };
 int queries=0,cert=0,fixes=0,opened=0,repaired=0,bestMoves=0;
 II linear(Link u,LL bill2){
    return II(500000)*H*bill2+II(2)*capB*H*u.risk-II(1000000)*capB*u.gain;
 }
 Mat root(const Seq&p,Sol v){
    reference(p); H=Q+v.arcs.gain;
    off=linear(edgeSum-v.arcs,2*(base-v.bill));
    Mat a{};
    for(int i=0;i<k;++i){
       LL tab[Max];int e=0;tab[0]=0;
       for(int j=0;j<k;++j)if(i!=j){
         int len=h[j].b-h[j].a;
         // Conditionally charge the cheapest side partition at each preceding mass.
         for(int r=e+len;r>=0;--r){
            LL x=INF;
            if(r<=e&&tab[r]<INF)x=tab[r]+cross(i,j);
            if(r>=len&&tab[r-len]<INF)x=min(x,tab[r-len]+cross(j,i));
            tab[r]=x;
         }
         e+=len;
       }
       a.l[i]=h[i].l; a.r[i]=h[i].r;
       for(int s=h[i].l;s<=h[i].r;++s){
          LL mini=INF;
          for(int r=max(0,L[i]-s);r<=min(e,R[i]-s);++r)mini=min(mini,tab[r]);
          if(mini==INF){cost[i][s]=big;continue;}
          mini=max(mini,lower(i,s));
          cost[i][s]=linear(touch(p,i,s),fixed(i,s)*2+mini);
       }
    }
    match(cost,big,a.to,a.u,a.v);a.val=off;
    for(int i=0;i<k;++i)a.val+=cost[i][a.to[i]];
    return a;
 }
 // Restrict row x to [l,r]. All unmatched columns have equal distance
 // because they can be assigned to equivalent zero-cost padding rows.
 bool restrict_row(Mat&a,int x,int l,int r){
   l=max(l,a.l[x]);r=min(r,a.r[x]);if(l>r)return false;
   a.l[x]=l;a.r[x]=r;int start=a.to[x];
   if(l<=start&&start<=r)return true;
   int inv[Max],path[Max+1],freeCount=m+1-k;
   bool seen[Max]{};
   II d[Max],fd=big;
   fill_n(inv,m+1,-1);fill_n(d,m+1,big);
   for(int i=0;i<k;++i)inv[a.to[i]]=i;
   d[start]=0;
   auto relax=[&](int i,int t,II q){
     if(t<a.l[i]||t>a.r[i]||cost[i][t]==big)return;
     int s=a.to[i];
     II h=cost[i][t]-a.u[i]-a.v[t]+q;
     if(h<d[s])d[s]=h,path[s]=t;
   };
   bool settled=false;
   for(int it=0;it<k+(freeCount!=0);++it){
      II best=big;int t=-1;
      for(int i=0;i<k;++i){
         int j=a.to[i];if(!seen[j]&&d[j]<best)t=j,best=d[j];
      }
      if(freeCount&&!settled&&fd<best){
         settled=true;
         for(int q=0;q<=m;++q)if(inv[q]<0){
             d[q]=fd;
             for(int i=0;i<k;++i)if(!seen[a.to[i]])relax(i,q,fd);
         }
      }else{
         if(t==-1)break;
         seen[t]=true;
         if(freeCount&&!settled&&best-a.v[t]<fd)fd=best-a.v[t],path[m+1]=t;
         for(int i=0;i<k;++i)if(!seen[a.to[i]])relax(i,t,best);
      }
   }
   II excess=big;int choose=-1;
   for(int t=l;t<=r;++t)if(d[t]!=big&&cost[x][t]!=big){
      II y=cost[x][t]-a.u[x]-a.v[t]+d[t];
      if(y<excess)excess=y,choose=t;
   }
   if(choose<0)return false;
   II norm=freeCount?min(fd,excess):0;
   for(int i=0;i<k;++i)a.u[i]+=min(d[a.to[i]],excess)-norm;
   for(int t=0;t<=m;++t)a.v[t]+=norm-min(d[t],excess);
   a.val+=excess;a.u[x]+=excess;
   a.to[x]=choose;
   for(int t=choose;t!=start;){
     int i=inv[t];
     if(i<0)t=path[m+1];
     else a.to[i]=path[t],t=path[t];
   }
   ++fixes;
   return true;
 }
 struct Rule{int i,l,r;};
 vector<Rule> conflict(const Seq&p,const Mat&a,const Seq&q){
    vector<Rule> split; int pos[Max];for(int i=0;i<n;++i)pos[q[i]]=i;
    for(int t=0;t<n;++t){
      int u=q[t],x=id[u];
      for(int v:pre[u])if(pos[v]>t){
        int y=id[v]; assert(x>=0&&y>=0&&x!=y);
        int mid=(a.to[x]+a.to[y])/2;
        return {{y,0,mid},{x,mid+1,m}};
      }
      if(t>=Lo[u]&&t<=Hi[u])continue;
      int j=x<0?fp[u]:a.to[x];
      if(t>Hi[u]){
         if(x>=0)split.push_back({x,0,j-1});
         int b=j+(x<0);
         for(int i=0;i<k;++i)if(i!=x&&a.to[i]<b)split.push_back({i,b,m});
      }else{
         if(x>=0)split.push_back({x,j+1,m});
         int b=j;
         for(int i=0;i<k;++i)if(i!=x&&a.to[i]>b)split.push_back({i,0,b});
      }
      return split;
    }
    // Budget or linearization mismatch: exclude only the exact matching.
    for(int i=0;i<k;++i){
       if(a.to[i]>a.l[i])split.push_back({i,0,a.to[i]-1});
       if(a.to[i]<a.r[i])split.push_back({i,a.to[i]+1,m});
    }
    return split;
 }
 bool explore(const Seq&p,const Mat&a,Seq&best,Sol&v,int&left){
   if(a.val>=0)return true;
   if(left<=0)return false;
   --left;++opened;
   auto q=restore(p,a.to);auto z=eval(q);
   if(z.bill<=capB&&Q+z.arcs.gain>0){
      Link g=z.arcs-v.arcs;
      II val=II(capB)*g.risk+II(500000)*(z.bill-v.bill);
      II benefit=II(500000)*capB*g.gain;
      if(benefit>II(Q+z.arcs.gain)*val){
         v=z;best=q;++bestMoves;return false;
      }
      if(benefit>II(H)*val)return false; // inconclusive, not a certificate
   }
   auto r=conflict(p,a,q);
   for(auto c:r){
      if(left<=0)return false;
      auto b=a;
      if(restrict_row(b,c.i,c.l,c.r)&&!explore(p,b,best,v,left))return false;
   }
   return true;
 }
 void certificate(Seq&p,Sol&v,const vector<pair<int,int>>&seg){
    cut(p,seg);if(!k||(!Q&&!v.arcs.gain))return;
    Mat a=root(p,v);++queries;
    int left=12;
    Seq best;
    if(a.val>=0)++cert;
    else if(explore(p,a,best,v,left))++repaired;
    if(!best.empty()){p=move(best);}
 }
 void run(Seq&p,double end,bool test=false,int times=0){
   Sol v=eval(p);if(v.bill>capB)throw logic_error("invalid warm");
   auto init=score(v);
   vector<pair<int,int>>seg;
   int cuts[Max]; iota(cuts,cuts+n+1,0);double e[Max];
   while(times>0?loops+queries<times:sec()<end){
     seg.clear();
     int k=min(n/2,2+int(gen()%min(test?12:48,n)));
     double H=Q+v.arcs.gain;
     for(int i=0;i<=n;++i){
        auto t=arc[i?p[i-1]:n][i<n?p[i]:n];
        e[i]=t.gain-H*t.risk/500000.+double(gen()%65000);
     }
     nth_element(cuts,cuts+k*2,cuts+n+1,[&](int a,int b){return e[a]<e[b];});
     sort(cuts,cuts+2*k);
     for(int j=0;j<2*k;j+=2)seg.push_back({cuts[j],cuts[j+1]});
     if(test)certificate(p,v,seg);else trial(p,v,seg);
   }
   cerr<<setprecision(13)<<n<<" "<<init<<" "<<score(v)<<" "<<score(v)-init<<" "<<loops<<" "<<matches<<" "<<valid<<" "<<gains<<" "<<moved<<" "<<queries<<" "<<cert<<" "<<repaired<<" "<<fixes<<" "<<opened<<" "<<bestMoves<<" "<<sec()<<"\n";
 }
};
}
#ifndef SKEL_LIB
int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader rd;
 if(!rd.load()||!rd.finish())return 1;
 if(argc<2)return 2;
 ifstream in(argv[1]);Seq p(n);
 for(auto&u:p){if(!(in>>u))return 3;--u;}
 auto obj=make_unique<skeleton::D>();
 obj->run(p,argc>2?stod(argv[2]):.35,argc>3,argc>4?stoi(argv[4]):0);
 for(int i=0;i<n;++i)cout<<p[i]+1<<(i==n-1?'\n':' ');
}
#endif
