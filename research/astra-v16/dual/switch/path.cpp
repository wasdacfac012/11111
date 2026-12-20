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
struct Search:Board{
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
 void dfs(int d,int prev,I64 total){
   if(node>=stop)return;
   ++node;
   I64 room=total+after[d][prev]-rootW;
   if(Z(room)*capB<=Z(H)*500000*(bill-ref.bill)){++bounds;return;}
   if(d==k){
      ++leaves;
      Seq v=realize(chosen);assert(!v.empty());
      auto c=read_cost(v);
      assert(c.bill==bill);
      if(c.value()>best.value()){answer=v;best=c;++wins;}
      return;
   }
   int first=score[d][prev][1]+after[d+1][1]>score[d][prev][0]+after[d+1][0];
   for(int y:{first,1-first}){
      int st=top;
      if(score[d][prev][y]<=NEG/2){++prunes;continue;}
      chosen[order[d]]=y;
      bool ok=true;
      for(int w:use[d]){
          auto [x,v]=wireedge(w);
          if(!add(x,v)){ok=false;break;}
      }
      if(ok)dfs(d+1,y,total+score[d][prev][y]);else ++prunes;
      rollback(st);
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
    after[k][0]=after[k][1]=0;
    for(int i=k-1;i>=0;i--)for(int x=0;x<2;x++){
       after[i][x]=NEG;
       for(int y=0;y<2;y++){
          chosen[order[i]]=y;if(i)chosen[order[i-1]]=x;
          I64 s=0;
          for(int w:use[i]){auto [a,b]=wireedge(w);s+=value(a,b);}
          score[i][x][y]=s;
          after[i][x]=max(after[i][x],s+after[i+1][y]);
       }
    }
    stop=node+steps;
    dfs(0,0,init);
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
    s.build(s.answer,pool[j],rng);high=max(high,s.k);s.solve(rng,16000);
 }
 cerr<<setprecision(14)<<old<<' '<<s.best.value()<<' '<<pool.size()<<' '<<steps<<' '<<s.node<<' '<<s.bounds<<' '<<s.leaves<<' '<<s.wins<<' '<<s.prunes<<' '<<high<<' '<<s.fail<<' '<<sec()-t0<<'\n';
 for(int v:s.answer)cout<<v+1<<" ";
 cout<<"\n";
}
#endif
