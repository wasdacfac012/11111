#define SELFTEST
#include "switch.cpp"
namespace orbit{
const I64 NEG=-1000000000000000LL;
struct Piece{
 int t=0,l=0,h=0;
 bool front=false,back=false;
 Load d{};
 bitset<Max> set{},pre{},suc{};
};
struct Undo{int i,j,x,y,e;Piece old;I64 bill;};
// For a partially fixed setting, derive every single-switch domain under
// Hamiltonian connectivity by finding one tour and testing interval crossings.
struct Support{
 static constexpr int B=1024;
 int f[2*N],cycle[2*N],lead[2*N],rank[2*N],orientation[N],forced[N];
 int lo[2*B],hi[2*B];
 int get(int x){while(lead[x]!=x){lead[x]=lead[lead[x]];x=lead[x];}return x;}
 bool run(const Board&v,const int*status){
    int length=2*n+2;
    for(int i=0;i<length;++i)f[i]=(i+1==length?0:i+1),cycle[i]=-1;
    for(int i=0;i<v.k;++i)if(status[i]==1)swap(f[v.l[i]],f[v.r[i]]);
    int cnt=0;
    for(int i=0;i<length;++i)if(cycle[i]<0){
        for(int h=i;cycle[h]<0;h=f[h])cycle[h]=cnt;
        lead[cnt]=cnt;cnt++;
    }
    int linked=1;
    for(int i=0;i<v.k;i++){
        forced[i]=status[i];orientation[i]=status[i];
        if(status[i]>=0)continue;
        int a=get(cycle[v.l[i]]),b=get(cycle[v.r[i]]);
        orientation[i]=(a!=b);
        if(a!=b){lead[a]=b;++linked;swap(f[v.l[i]],f[v.r[i]]);}
    }
    if(linked!=cnt)return false;
    int m=1;
    while(m<length)m*=2;
    for(int i=0,j=0;i<length;++i,j=f[j])rank[j]=i;
    fill_n(lo+m,m,length);fill_n(hi+m,m,-1);
    for(int i=0;i<v.k;i++)if(status[i]<0){
       int a=rank[v.l[i]],b=rank[v.r[i]];
       lo[m+a]=hi[m+a]=b;lo[m+b]=hi[m+b]=a;
    }
    for(int i=m-1;i;--i){lo[i]=min(lo[2*i],lo[2*i+1]);hi[i]=max(hi[2*i],hi[2*i+1]);}
    for(int i=0;i<v.k;i++)if(status[i]<0){
       int a=rank[v.l[i]],b=rank[v.r[i]];if(a>b)swap(a,b);
       int l=m+a+1,r=m+b;bool witness=false;
       while(l<r&&!witness){
          if(l&1){witness|=lo[l]<a||hi[l]>b;++l;}
          if(r&1){--r;witness|=lo[r]<a||hi[r]>b;}
          l/=2;r/=2;
       }
       if(!witness)forced[i]=orientation[i];
    }
    return true;
 }
};

struct Search:Board{
 Support support;
 int head[N],tail[N],slot[N],alive[N],count;
 Piece part[N];
 Undo undo[N];int top;
 I64 bill,H,rootW; Cost ref,best;Seq answer;
 I64 node=0,stop=0,bounds=0,prunes=0,raw=0,leaves=0,wins=0,fail=0;
 int order[N],chosen[N],index[N];Seq use[N];
 I64 score[N][2][2],after[N][2];
 int label[N],comp[N];
 static I64 ab(const Piece&x,const Piece&y){return x.d.tok*y.d.fee;}
 static I64 floor2(const Piece&x,const Piece&y){
    if(x.front||y.back)return ab(x,y);
    if(x.back||y.front)return ab(y,x);
    return min(ab(x,y),ab(y,x));
 }
 void reset(){
    count=n+2;top=0;bill=fixedBill;
    for(int i=0;i<=n+1;i++){
        head[i]=tail[i]=slot[i]=alive[i]=i;
        Piece &x=part[i];x=Piece{};
        if(i<n){
           x.t=1;x.l=Lo[i];x.h=Hi[i];x.d=job[i];x.set.set(i);
           x.pre=preds[i];x.suc=succs[i];
        }else{
           x.l=x.h=i==n?0:n;x.front=i==n;x.back=i==n+1;
        }
        for(int j=0;j<i;j++)bill+=floor2(x,part[j]);
    }
 }
 bool add(int x,int y){
    if(y==n)y=n+1;
    int i=head[x],j=y;
    if(i==j)return false;
    assert(tail[i]==x&&head[y]==y);
    Piece &u=part[i],&v=part[j]; Piece w;
    w.t=u.t+v.t;
    w.l=max(u.l,v.l-u.t);w.h=min(u.h,v.h-u.t);
    if(w.l>w.h)return false;
    if((u.pre&v.set).any())return false;
    w.set=u.set|v.set;
    w.pre=(u.pre|v.pre)&~w.set;w.suc=(u.suc|v.suc)&~w.set;
    if((w.pre&w.suc).any())return false;
    w.l=max(w.l,int(w.pre.count()));w.h=min(w.h,n-w.t-int(w.suc.count()));
    if(w.l>w.h)return false;
    w.d=u.d+v.d;
    w.front=u.front||v.front;w.back=u.back||v.back;
    I64 lower=bill;
    if(!flat){
        lower+=ab(u,v)-floor2(u,v);
        for(int t=0;t<count;t++){
           int a=alive[t];if(a==i||a==j)continue;
           const Piece &z=part[a];lower+=floor2(w,z)-floor2(u,z)-floor2(v,z);
        }
    }
    if(lower>capB)return false;
    undo[top++]={i,j,x,tail[j],slot[j],u,bill};
    int m=slot[j],b=alive[--count];alive[m]=b;slot[b]=m;
    u=w;bill=lower;
    tail[i]=tail[j];head[tail[i]]=i;
    return true;
 }
 void rollback(int z){
    while(top>z){
       auto&v=undo[--top];
       head[v.y]=v.j;tail[v.i]=v.x;part[v.i]=v.old;bill=v.bill;
       int h=alive[v.e];alive[count]=h;slot[h]=count++;alive[v.e]=v.j;slot[v.j]=v.e;
    }
 }
 pair<int,int> wireedge(int w)const{
   int x=source(va[w]>=0&&chosen[va[w]]?a[w]:w);
   int y=target(vb[w]>=0&&chosen[vb[w]]?b[w]:w);
   return {x,y};
 }
 I64 value(int x,int y)const{
   if(x==n&&y==n)return NEG;
   if(x==n){if(Lo[y]>0)return NEG;}
   else if(y==n){if(Hi[x]+1<n)return NEG;}
   else if(x==y||preds[x][y]||(succs[x]&preds[y]).any()||Hi[y]<Lo[x]+1||Lo[y]>Hi[x]+1)return NEG;
   return arc[x][y].gain*500000LL-H*arc[x][y].risk;
 }
 void makeOrder(mt19937_64&rng){
   int adj[N][2],deg[N]={},seen[N]={};
   for(int r=0;r<=n;r++){
      int x=va[r],y=vb[r];
      if(x>=0&&y>=0)adj[x][deg[x]++]=y,adj[y][deg[y]++]=x;
   }
   vector<Seq> parts;
   for(int i=0;i<k;i++)if(deg[i]<=1&&!seen[i]){
      Seq code;
      for(int j=i;j>=0;){
         code.push_back(j);seen[j]=1;int next=-1;
         for(int p=0;p<deg[j];p++)if(!seen[adj[j][p]])next=adj[j][p];
         j=next;
      }
      if(rng()&1)reverse(code.begin(),code.end());
      parts.push_back(code);
   }
   shuffle(parts.begin(),parts.end(),rng);
   if(rng()&1)stable_sort(parts.begin(),parts.end(),[](auto&a,auto&b){return a.size()<b.size();});
   int pos=0;
   for(auto&w:parts)for(int u:w){order[pos]=u;index[u]=pos++;assert(seen[u]);}
   assert(pos==k);
 }
 I64 forward[N][2],fixes=0;
 I64 allowed(int x,int y)const{
    int i=head[x],j=(y==n?n+1:y);
    if(i==j)return NEG;
    const Piece&u=part[i];const Piece&v=part[j];
    int lo=max(u.l,v.l-u.t),hi=min(u.h,v.h-u.t);
    if(lo>hi)return NEG;
    if((u.pre&v.set).any())return NEG;
    auto cover=~(u.set|v.set);
    auto r=(u.pre|v.pre)&cover,s=(u.suc|v.suc)&cover;
    if((r&s).any())return NEG;
    lo=max(lo,int(r.count()));hi=min(hi,n-u.t-v.t-int(s.count()));
    if(lo>hi)return NEG;
    I64 cs=flat?0:ab(u,v)-floor2(u,v);
    if(cs+bill>capB)return NEG;
    I64 reward=arc[x][y].gain*500000LL-H*arc[x][y].risk;
    if(cs&&capB>0)reward-=I64(Z(H)*500000*cs/capB);
    return reward;
 }
 bool lock(int u,int x,I64 &sum){
    chosen[u]=x;
    for(int w:{l[u]/2,r[u]/2}){
       if((va[w]>=0&&chosen[va[w]]<0)||(vb[w]>=0&&chosen[vb[w]]<0))continue;
       auto [i,j]=wireedge(w);
       if(!add(i,j))return false;
       sum+=arc[i][j].gain*500000LL-H*arc[i][j].risk;
    }
    return true;
 }
 inline bool scoreOK(I64 s,I64 total)const{
    if(s<=NEG/2)return false;
    if(Q+ref.gain==0)return true;
    return Z(total+s-rootW)*capB>Z(H)*500000*(bill-ref.bill);
 }
 int forced[N];
 void dfs2(int d,I64 total){
    if(node>=stop)return;
    ++node;
    if(d==k){
      if(!scoreOK(0,total)){++bounds;return;}
      ++leaves;
      Seq v=realize(chosen);assert(!v.empty());
      auto c=read_cost(v);assert(c.bill==bill);
      if(c.value()>best.value()){answer=v;best=c;++wins;}
      return;
    }
    if(!support.run(*this,chosen)){++prunes;return;}
    after[k][0]=after[k][1]=0;
    for(int t=k-1;t>=0;--t){
       int curr=order[t],prev=t?order[t-1]:-1;
       after[t][0]=after[t][1]=NEG;
       for(int x=0;x<2;++x)for(int y=0;y<2;++y){
          I64 q=0;
          if((support.forced[curr]>=0&&support.forced[curr]!=y)||(prev>=0&&support.forced[prev]>=0&&support.forced[prev]!=x))q=NEG;
          else for(int w:use[t]){
             int ia=va[w],ib=vb[w];
             if((ia<0||chosen[ia]>=0)&&(ib<0||chosen[ib]>=0))continue;
             int a0=ia<0?0:ia==curr?y:x;
             int b0=ib<0?0:ib==curr?y:x;
             I64 a1=allowed(source(a0?a[w]:w),target(b0?b[w]:w));
             if(a1<=NEG/2){q=NEG;break;}
             q+=a1;
          }
          score[t][x][y]=q;
          if(q>NEG/2&&after[t+1][y]>NEG/2)after[t][x]=max(after[t][x],q+after[t+1][y]);
       }
       if(max(after[t][0],after[t][1])<=NEG/2){++prunes;return;}
    }
    if(!scoreOK(after[0][0],total)){++bounds;return;}
    I64 bestGap=-1;
    int j=-1,v=-1;int len=d;
    forward[0][0]=forward[0][1]=0;
    for(int t=0;t<k;t++){
       I64 g[2];
       for(int y=0;y<2;++y){
          forward[t+1][y]=max(forward[t][0]+score[t][0][y],forward[t][1]+score[t][1][y]);
          g[y]=forward[t+1][y]+after[t+1][y];
       }
       int u=order[t];
       if(chosen[u]>=0)continue;
       int x=g[1]>g[0];
       if(!scoreOK(g[1-x],total)){
          forced[len++]=2*u+x;
       }else if(abs(g[1]-g[0])>bestGap){
          bestGap=abs(g[1]-g[0]);j=u;v=x;
       }
    }
    int st=top;
    if(len>d){
       fixes+=len-d;int h=d;
       for(;h<len;){
          int a=forced[h++];
          if(!lock(a/2,a%2,total)){++prunes;break;}
          if(h==len)dfs2(len,total);
       }
       for(int y=d;y<h;++y)chosen[forced[y]/2]=-1;
       rollback(st);return;
    }
    assert(j>=0);
    for(int a:{v,1-v}){
       I64 g=total;
       if(lock(j,a,g))dfs2(d+1,g);else ++prunes;
       chosen[j]=-1;rollback(st);
       if(node>=stop)return;
    }
 }
 void solve(mt19937_64&rng,int steps){
    reset();ref=read_cost(p);H=max(1LL,Q+ref.gain);rootW=ref.gain*500000LL-H*ref.risk;
    makeOrder(rng);
    for(int i=0;i<k;i++)use[i].clear();
    I64 init=0;
    for(int w=0;w<=n;w++){
       int a=va[w]<0?-1:index[va[w]],b=vb[w]<0?-1:index[vb[w]];
       int j=max(a,b);
       if(j>=0){
          if(min(a,b)>=0)assert(abs(a-b)==1);
          use[j].push_back(w);
       }else{
          auto [x,y]=wireedge(w);
          bool ok=add(x,y);assert(ok);
          init+=value(x,y);
       }
    }
    stop=node+steps;
    fill_n(chosen,k,-1);
    dfs2(0,init);
    fail+=node>=stop;
 }
};
}
#ifndef CHECK
int main(int argc,char**argv){
 using namespace orbit;
 if(argc<2)return 2;
 AstraTextReader reader;if(!reader.load()||!reader.finish())return 3;
 int steps=argc>=3?atoi(argv[2]):12;
 mt19937_64 rng(argc>=4?atoll(argv[3]):15076213);
 ifstream f(argv[1]);vector<Seq> pool;
 while(true){
   Seq x(n);if(!(f>>x[0]))break;
   for(int i=1;i<n;++i)if(!(f>>x[i]))return 4;
   for(int&i:x)--i;
   auto y=read_cost(x);if(y.bill>capB)return 5;
   if(find(pool.begin(),pool.end(),x)==pool.end())pool.push_back(x);
 }
 if(pool.empty())return 6;
 sort(pool.begin(),pool.end(),[](const Seq&x,const Seq&y){return read_cost(x).value()>read_cost(y).value();});
 auto obj=make_unique<Search>();auto&s=*obj;s.answer=pool[0];s.best=read_cost(s.answer);
 LD old=s.best.value();double t0=sec();int high=0;
 for(int step=0;step<steps&&pool.size()>=2;++step){
    int j=1+step%(pool.size()-1);
    s.build(s.answer,pool[j],rng);high=max(high,s.k);s.solve(rng,350);
 }
 cerr<<setprecision(14)<<old<<' '<<s.best.value()<<' '<<pool.size()<<' '<<steps<<' '<<s.node<<' '<<s.bounds<<' '<<s.leaves<<' '<<s.wins<<' '<<s.prunes<<' '<<high<<' '<<s.fail<<' '<<sec()-t0<<'\n';
 for(int v:s.answer)cout<<v+1<<" ";
 cout<<"\n";
}
#endif
