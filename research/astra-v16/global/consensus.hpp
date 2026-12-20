#pragma once
// Exact scalar optimization over the common-order poset of two full routes.
// The lexicographic index of a decreasing subsequence is a topological rank.
namespace consensus {
using namespace routing;
constexpr int N=Max+1;
constexpr int LIM=7000000;
struct Envelope{
  int y[N],task[N],jump[N][N],inside[N][N],a[N],size[N],labels[N];
  I64 mass[N][N];
  uint64_t upto[N][8]{};
  vector<int> children[N];
  int ideals=0,amount=0;
  double H,mu,end;
  vector<int> off;
  vector<unsigned> code;
  vector<double> val;
  int built=0,filled=0;
  bool prepare(const Seq&p,const Seq&q){
    int inv[N];for(int i=0;i<n;i++)inv[q[i]]=i+1;
    y[n+1]=0;task[0]=n;
    for(int i=1;i<=n;i++)task[i]=p[i-1],y[i]=inv[p[i-1]];
    for(int i=1;i<=n+1;i++){
      children[i].clear();
      size[i]=1;labels[i]=0;
      for(int j=1;j<i;j++)if(y[j]>y[i]){
        children[i].push_back(j);jump[i][j]=size[i];
        size[i]+=size[j]; labels[i]+=labels[j]+size[j];
        if(labels[i]>=LIM)return false;
      }
    }
    ideals=size[n+1];amount=1+labels[n+1];return true;
  }
  int erase(int id,int j){
    int upper=a[j-1],x=a[j],lower=a[j+1];
    id-=jump[upper][x]+(lower?jump[x][lower]:0);
    // The uncovered maximal points are the NE skyline of the rectangle
    // (lower,x) times (y[upper],y[x]). Rank them from right to left.
    for(int w=(x-1)>>6;w>=lower>>6;w--){
       uint64_t m=upto[y[x]-1][w]&~upto[y[upper]][w];
       if(w==(x-1)>>6)m&=(~0ULL)>>(63-((x-1)&63));
       if(w==lower>>6)m&=(~1ULL)<<(lower&63);
       while(m){
         int i=64*w+63-__builtin_clzll(m);
         id+=jump[upper][i];upper=i;
         m&=~upto[y[i]][w];
       }
    }
    return id+(lower?jump[upper][lower]:0);
  }
  bool visit(int d,int t,I64 tok){
    int id=built++;
    off[id]=filled;
    if((id&2047)==0&&sec()>=end)return false;
    if(d==0){val[0]=0;code[0]=n;filled=1;}
    else{
      a[d+1]=0;
      for(int j=1;j<=d;j++){
         int x=task[a[j]],loc=filled++;
         double best=-1.e99;int from=0;
         if(t-1>=Lo[x]&&t-1<=Hi[x]){
           int parent=erase(id,j);
           for(int l=off[parent];l<off[parent+1];l++){
             int prev=code[l]&511;
             auto e=arc[prev][x];double u=val[l]+e.gain-H*e.risk/500000.;
             if(u>best){best=u;from=l;}
           }
         }
         val[loc]=best-H*mu*invB*((tok-job[x].tok)*job[x].fee);
         code[loc]=unsigned(x)|(unsigned(from)<<9);
      }
    }
    int x=a[d];
    for(int i:children[x]){
       a[d+1]=i;
       if(!visit(d+1,t+inside[i][y[i]]-inside[i][y[x]],tok+mass[i][y[i]]-mass[i][y[x]]))return false;
    }
    return true;
  }
  Seq solve(const Seq&p,const Seq&q,double h,double eta,double deadline){
    if(!prepare(p,q))return {};
    H=h;mu=eta;end=deadline;
    memset(upto,0,sizeof(upto));
    for(int i=1;i<=n;i++)for(int j=1;j<=n;j++){
      bool in=y[i]<=j;
      inside[i][j]=inside[i-1][j]+in;
      mass[i][j]=mass[i-1][j]+(in?job[task[i]].tok:0);
      if(in)upto[j][i>>6]|=1ULL<<(i&63);
    }
    val.resize(amount);code.resize(amount);off.resize(ideals+1);a[0]=n+1;built=filled=0;
    if(!visit(0,0,0))return {};
    assert(ideals==built&&filled==amount);
    int r=max_element(val.begin()+off[ideals-1],val.end())-val.begin();
    if(val[r]<-1.e90)return {};
    Seq out(n);for(int i=n-1;i>=0;i--){out[i]=code[r]&511;r=code[r]>>9;}
    return out;
  }
};
}
