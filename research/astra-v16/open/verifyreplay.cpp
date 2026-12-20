#include "io.hpp"
using namespace routing;
constexpr int N=Max,K=16;
struct Cut {
  uint8_t p[K]{};
  bool operator==(const Cut&o)const{return memcmp(p,o.p,K)==0;}
  unsigned hash()const{unsigned v=1;for(auto x:p)v=v*79+x;return v;}
};
struct Cover {
 int m,idx[N]{},axis[N]{},at[K][N]{},l[K]{};
 Cut flip(Cut q)const{for(int i=0;i<m;i++)q.p[i]=l[i]-q.p[i];return q;}
};
struct Potential {const Cover*cover;int axis[Max];bool reverse;};
struct Explore {vector<unsigned> trace;int offset[N]{},depth;};
vector<Seq> saved;
void keep(const Seq&p){saved.push_back(p);}
#include "replay.inc"
int main(){
 mt19937 rng(632419);
 long long orders=0,supported=0,edges=0,relax=0,kept=0;
 for(int test=0;test<250;test++){
    Cover c{};n=4+rng()%5;c.m=2+rng()%(n-1);
    vector<int> chain(n);for(int i=0;i<n;i++)chain[i]=i<c.m?i:rng()%c.m;
    shuffle(chain.begin(),chain.end(),rng);int H=1;
    for(int x=0;x<n;x++){
        int a=chain[x];c.axis[x]=a;c.idx[x]=c.l[a];c.at[a][c.l[a]++]=x;
        Lo[x]=rng()%(x+1);Hi[x]=x+rng()%(n-x);
        job[x]={int(rng()%50000),int(1+rng()%10000)};
        H+=rng()%200001;
        preds[x].reset();pre[x].clear();
        for(int y=0;y<x;y++)if(c.axis[y]==a||rng()%15==0){
            preds[x].set(y);preds[x]|=preds[y];pre[x].push_back(y);
        }
        for(int y=0;y<n;y++)arc[x][y]={int(rng()%100001),int(rng()%1001)};
        arc[n][x]={};
    }
    capB=1+(rng()%10000)*10000000LL;fixedBill=0;
    Seq p(n);iota(p.begin(),p.end(),0);
    vector<Seq> routes;
    do{++orders;if(eval(p).bill<INF)routes.push_back(p);}while(next_permutation(p.begin(),p.end()));
    auto score=[&](const Seq&p){
        auto s=eval(p);assert(s.bill<INF);
        return __int128(500000LL*s.arcs.gain-1LL*H*s.arcs.risk)*capB-__int128(500000LL*H)*s.bill;
    };
    AllReplay all;set<int> masks;
    int phases=2+rng()%6;
    for(int i=0;i<phases;i++){
       auto q=routes[rng()%routes.size()];int bits=0;
       for(int x:q)bits|=1<<x,masks.insert(bits);
       Potential d{};d.cover=&c;d.reverse=i&1;
       copy_n(c.axis,n,d.axis);if(d.reverse)reverse(q.begin(),q.end());
       Explore e;e.depth=n;
       for(int k=1;k<=n;k++)e.offset[k]=e.trace.size(),e.trace.push_back(q[k-1]),e.trace.push_back(n);
       assert(all.recover(d,e,1e50));
    }
    __int128 target=AllReplay::neg;
    for(auto&v:routes){
       bool ok=true;int bits=0;
       for(int x:v)if(!masks.count(bits|=1<<x))ok=false;
       if(ok)target=max(target,score(v)),++supported;
    }
    saved.clear();
    assert(all.solve(c,H,1e50)&&all.optimum==target);
    __int128 got=AllReplay::neg;
    for(auto&r:saved){got=max(got,score(r));++kept;}
    assert(got==target);
    edges+=all.arcs;relax+=all.cross;
 }
 cout<<"instances 250 orders "<<orders<<" supported "<<supported<<" labels "<<edges<<" relaxations "<<relax<<" reconstructions "<<kept<<" errors 0\n";
}
