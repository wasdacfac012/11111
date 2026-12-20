#define SELFTEST
#include "switch.cpp"
using namespace orbit;
struct Stats {
 I64 total=0,bad=0,cubes=0,mixed=0,valid=0,wins=0,changed=0;
 int big=0;
};
int main(int argc,char**argv){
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
 Seq ans=pool[0];Cost best=read_cost(ans);LD old=best.value();double t0=sec();
 Board v;Stats st;
 for(int step=0;step<steps&&pool.size()>=2;++step){
    int j=1+step%(pool.size()-1);
    if(ans==pool[j])continue;
    v.build(ans,pool[j],rng);
    int adj[N][2],deg[N]={},seen[N]={};
    for(int r=0;r<=n;r++){
       int x=v.va[r],y=v.vb[r];
       if(x>=0&&y>=0)adj[x][deg[x]++]=y,adj[y][deg[y]++]=x;
    }
    for(int a=0;a<v.k;a++)if(deg[a]<=1&&!seen[a]){
       Seq order;
       for(int h=a;h>=0;){
          order.push_back(h);seen[h]=true;
          int u=-1;for(int r=0;r<deg[h];++r)if(!seen[adj[h][r]])u=adj[h][r];
          h=u;
       }
       ++st.cubes;int m=order.size();st.big=max(st.big,m);
       for(int l=0;l<m;++l){
          int y[N]={};
          for(int r=l;r+1<m;r+=2){
             y[order[r]]=y[order[r+1]]=1;++st.total;
             Seq q=v.realize(y);
             if(q.empty()){++st.bad;continue;}
             bool mix=q!=v.p&&q!=v.q;
             st.mixed+=mix;
             auto c=read_cost(q);if(c.bill>capB)continue;
             ++st.valid;st.changed+=mix;
             if(c.value()>best.value()){ans=q;best=c;++st.wins;}
          }
       }
    }
    for(int i=0;i<v.k;i++)assert(seen[i]);
 }
 cerr<<setprecision(14)<<old<<' '<<best.value()<<' '<<pool.size()<<' '<<st.cubes<<' '<<st.total<<' '<<st.mixed<<' '<<st.valid<<' '<<st.wins<<' '<<st.changed<<' '<<st.big<<' '<<st.bad<<' '<<sec()-t0<<'\n';
 for(int v:ans)cout<<v+1<<" ";
 cout<<"\n";
}
