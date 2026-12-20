#pragma once
namespace axes {
using namespace routing;
constexpr int K=8;
struct Solver {
 using Row=array<int,K>;
 using Mask=bitset<Max>;
 Row prefix[Max],need[Max],stride[Max],cap[Max],chainlen;
 int owner[Max],place[Max],blocks[Max],volume=0,k=0;
 int chain[K][Max];
 I64 tokens[K][Max],price[Max],span[Max];
 Seq ref;
 bool backward;
 vector<double> val;
 vector<unsigned char> from;
 double weight[Max][Max],H;
 int sizeAt(int r){
   int count=1;
   for(int a=0;a<k;a++){
      stride[r][a]=count;
      if(cap[r][a]+1>2000000/count)return 2000001;
      count*=cap[r][a]+1;
   }
   return count;
 }
 // Axis colors must preserve every accepted witness in the chosen pool.
 bool cover(const vector<Seq>&p,int take,int width,bool rev){
    ref=p[0];backward=rev;
    if(rev)reverse(ref.begin(),ref.end());
    Mask both[Max],all;
    for(int i=0;i<n;i++)all.set(i);
    for(int i=0;i<n;i++)both[i]=all;
    for(int h=0;h<take;h++){
       Mask seen;
       for(int i=0;i<n;i++){
         int x=p[h][rev?n-1-i:i];both[x]&=seen;seen.set(x);
       }
    }
    k=0;chainlen={};
    for(int i=0;i<n;i++){
       int x=ref[i],choose=-1;
       place[x]=i;
       for(int c=0;c<k;c++){
          int j=chain[c][chainlen[c]];
          if(both[x][ref[j]]&&(choose<0||chain[choose][chainlen[choose]]<j))choose=c;
       }
       if(choose<0){
          if(k==width)return false;
          choose=k++;
       }
       owner[x]=choose;
       int l=++chainlen[choose];chain[choose][l]=i;
       prefix[i]=chainlen;cap[i]={};
    }
    for(int h=1;h<take;h++){
       Row now{};int far=-1;
       for(int i=0;i<n;i++){
         int x=p[h][rev?n-1-i:i];++now[owner[x]];
         if(place[x]<=far)continue;
         far=place[x];auto&u=cap[far];
         for(int a=0;a<k;a++)u[a]=max(u[a],prefix[far][a]-now[a]);
       }
    }
    return true;
 }
 bool allocate(int maxstates,int extra,mt19937&g){
    int initial=0;
    for(int r=0;r<n;r++){
       initial+=sizeAt(r);
       if(initial>maxstates)return false;
    }
    volume=0;
    int budget=maxstates;
    for(int r=0;r<n;r++){
       int size=sizeAt(r),orig=size,free=budget-initial;
       int limit=min(size+free,max(extra,size));
       while(size<limit){
          int a=-1,s=INT_MAX;
          for(int c=0;c<k;c++)if(c!=owner[ref[r]]&&cap[r][c]<prefix[r][c]){
             int m=cap[r][c]+1;
             if(size+size/m>limit)continue;
             int z=(m*10)+(g()%11);
             if(z<s)s=z,a=c;
          }
          if(a<0)break;
          size+=size/(cap[r][a]+1);cap[r][a]++;
       }
       budget-=size;initial-=orig;
       blocks[r]=volume;volume+=size;
       assert(size==sizeAt(r));
    }
    blocks[n]=volume;
    return true;
 }
 void prepare(double scalar,double mu){
    H=scalar;
    for(int a=0;a<k;a++)tokens[a][0]=0;
    for(int i=0;i<n;i++){
       int x=ref[i],a=owner[x],r=prefix[i][a];
       auto[b,f]=job[x];
       if(backward)swap(b,f);
       tokens[a][r]=tokens[a][r-1]+b;price[x]=f;span[x]=b;
       need[x]={};
       for(int y:backward?post[x]:pre[x]){
         int z=owner[y];need[x][z]=max(need[x][z],prefix[place[y]][z]);
       }
       for(int y=0;y<=n;y++){
          auto e=backward?arc[x][y]:arc[y][x];
          weight[x][y]=e.gain-H*e.risk/500000.;
       }
    }
    val.assign(volume*k,-1e90);from.resize(volume*k);
 }
 void decode(int r,int id,Row&q){
    int code=id-blocks[r];
    for(int a=k-1;a>=0;a--){
       int d=code/stride[r][a];code-=d*stride[r][a];q[a]=prefix[r][a]-d;
    }
 }
 int parent(int r,int id,int a,const Row&q,Row&prev){
    prev=q;if(!prev[a])return -2;
    prev[a]--;
    if(a!=owner[ref[r]]){
       if(prefix[r][a]-q[a]==cap[r][a])return -2;
       return id+stride[r][a];
    }
    int s=-1;
    for(int b=0;b<k;b++)if(prev[b])s=max(s,chain[b][prev[b]]);
    if(s<0)return -1;
    int j=blocks[s];
    for(int b=0;b<k;b++){
       int pos=prefix[s][b]-prev[b];
       if(pos>cap[s][b])return -2;
       j+=stride[s][b]*pos;
    }
    return j;
 }
 Seq solve(double scalar,double mu,double until){
    prepare(scalar,mu);
    for(int r=0;r<n;r++){
      if((r&7)==0&&sec()>=until)return {};
      for(int id=blocks[r+1]-1;id>=blocks[r];id--){
         Row q{},prev{};int t=0,last[K];I64 sum=0;decode(r,id,q);
         for(int a=0;a<k;a++){
           t+=q[a];sum+=tokens[a][q[a]];
           last[a]=q[a]?ref[chain[a][q[a]]]:n;
         }
         int pos=backward?n-t:t-1;
         for(int a=0;a<k;a++)if(q[a]){
            int x=last[a];if(pos<Lo[x]||pos>Hi[x])continue;
            int par=parent(r,id,a,q,prev);if(par==-2)continue;
            bool ok=true;for(int b=0;b<k;b++)if(prev[b]<need[x][b]){ok=false;break;}
            if(!ok)continue;
            double best=-1e90;int which=0;
            if(par==-1)best=0;
            else for(int b=0;b<k;b++)if(prev[b]){
               int prevtask=a==b?ref[chain[a][prev[a]]]:last[b];
               double z=val[par*k+b]+weight[x][prevtask];
               if(z>best)best=z,which=b;
            }
            val[id*k+a]=best-((sum-span[x])*price[x])*(H*mu*invB);
            from[id*k+a]=which;
         }
      }
    }
    int r=n-1,id=blocks[r],a=max_element(&val[id*k],&val[id*k]+k)-&val[id*k];Seq ans(n);
    if(val[id*k+a]<-1e80)return {};
    Row q=chainlen,prev{};
    for(int t=n;t>0;t--){
      ans[backward?n-t:t-1]=ref[chain[a][q[a]]];
      int w=from[id*k+a];id=parent(r,id,a,q,prev);a=w;q=prev;
      if(t==1)break;
      while(id<blocks[r])r--;
    }
    return ans;
 }
};
}
