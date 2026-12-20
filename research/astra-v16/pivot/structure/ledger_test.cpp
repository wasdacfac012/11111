#define LEDGER_TEST
#include "ledger_run.cpp"
using Z=__int128_t;
int main(){
 auto e=make_unique<Engine>();mt19937 gen(843713);L total=0,feasible=0,better=0;
 for(int z=0;z<240;z++){
    int n=e->n=5+gen()%4; e->B=10000000000LL;e->Q=450000;
    e->p.resize(n);iota(e->p.begin(),e->p.end(),0);shuffle(e->p.begin(),e->p.end(),gen);
    int width=1+gen()%3,d=1+gen()%width,offset=gen()%2;
    if(z%3==0)width=d=1;
    for(int i=0;i<=n;i++){
       e->pre[i].clear();e->post[i].clear();e->parents[i].reset();
       e->data[i]={};for(int j=0;j<=n;j++)e->edges[i][j]={};
    }
    for(int t=0;t<n;t++){
       int i=e->p[t];e->data[i]={int(gen()%50001),int(1+gen()%10000),t==0||z%3?0:int(gen()%(t+1)),z%3?n-1:int(t+gen()%(n-t))};
       for(int j=0;j<n;j++)e->edges[i][j]={int(gen()%100001),int(gen()%1001)};
       for(int u=0;u<t;u++)if(z%2&&gen()%6==0){int y=e->p[u];e->pre[i].push_back(y);e->post[y].push_back(i);e->parents[i].set(y);}
    }
    int H=300000+gen()%1000000;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)e->gain[i][j]=e->edges[i][j].g-H*double(e->edges[i][j].r)/500000.;
    e->rate=double(H)/e->B;e->setup(width,d,offset);
    auto q=e->solve();
    auto score=[&](const Seq&t){auto v=e->evaluate(t);return Z(500000)*e->B*v.g-Z(H)*e->B*v.r-Z(H)*500000*v.cost;};
    int own[N];fill_n(own,n,-1);for(auto&a:e->blocks)for(int t=a.l;t<a.h;t++)own[t]=a.l;
    auto valid=[&](const Seq&v){
       bitset<N> seen;
       for(int i=0;i<n;i++){
          int y=v[i];if(own[i]<0&&e->p[i]!=y)return false;
          if(i<e->data[y].l||i>e->data[y].h||(e->parents[y]&~seen).any())return false;
          seen.set(y);
       }
       int crossing=0;
       for(auto&a:e->blocks){
          int base=0,newset=0;
          for(int t=a.l;t<a.h;t++)base|=1<<t,newset|=1<<e->at[v[t]];
          if(newset!=base){
             for(int mask:{base&~newset,newset&~base}){
                int t=__builtin_ctz(mask);
                if(mask!=((1<<d)-1)<<t||own[t]<0||own[t+d-1]!=own[t])return false;
             }
          }
          crossing|=newset;if(__builtin_popcount(unsigned(crossing)>>a.t)>d)return false;
       }
       return true;
    };
    if(!valid(q)){
 cerr<<"bad "<<z<<" width "<<width<<" d "<<d<<" offset "<<offset<<" n "<<n<<"\n";
 for(int i:e->p)cerr<<i<<" ";cerr<<"\n";for(int i:q)cerr<<i<<" ";cerr<<"\n";
 for(auto&m:e->blocks)cerr<<m.l<<" "<<m.h<<" "<<m.t<<"\n";
 for(int i:e->p){cerr<<"task "<<i<<" pre ";for(int v:e->pre[i])cerr<<v<<" ";cerr<<"boundary "<<e->info[e->at[i]].early<<" "<<e->info[e->at[i]].late<<"\n";}for(auto s:e->log)cerr<<s.prev<<" "<<s.out<<" "<<s.in<<"\n";
 cerr<<"check "<<L(score(q)/Z(100000000000LL))<<"\n";return 4;
 }
 auto orig=score(e->p),best=orig;
    Seq v=e->p;sort(v.begin(),v.end());
    do{total++;if(valid(v)){feasible++;best=max(best,score(v));}}while(next_permutation(v.begin(),v.end()));
    assert(score(q)==best);better+=best>orig;
 }
 cout<<"cases 240 permutations "<<total<<" permitted "<<feasible<<" scalar_better "<<better<<" discrepancies 0\n";
}
