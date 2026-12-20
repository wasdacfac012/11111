// Independent cold construction via cycle covers and minimum-cost circuit join.
// Usage < instance [optional development-only reference for comparison].
#include "../refund/ap.hpp"
#include "reconnect.hpp"
using namespace routing;
using namespace routing::recover;
struct Exchange{
 Charges table;Matching ap;
 double fee[Max][Max],value[Max][Max];
 Seq best;
 double top=-1e90;
 mt19937_64 rng{141883};
 int nr=0,tours=0,legal=0,paid=0,steps=0,changes=0;
 double gain(const Sol&s){return log(max(1.,Q+double(s.arcs.gain)))-s.arcs.risk/500000.-s.bill*invB;}
 bool take(Seq p){
    auto s=eval(p);
    if(s.bill==INF)return false;
    ++legal;if(s.bill>capB)return false;
    paid++;
    if(gain(s)>top)best=move(p),top=gain(s),changes++;
    return true;
 }
 // Release/deadline closure and Hall equality for prefix completions.
 Seq enforce(const Seq&priority){
    int due[Max]{},deg[Max]{},rank[Max]{};
    bitset<Max> left;
    Seq result;result.reserve(n);
    for(int i=0;i<n;i++){
       ++due[Hi[i]];deg[i]=pre[i].size();rank[priority[i]]=i;left.set(i);
    }
    int last=n;
    for(int t=0;t<n;t++){
       int cutoff=n-1;
       for(int u=t,k=0;u<n;u++)if((k+=due[u])>=u-t+1){cutoff=u;break;}
       int use=-1;
       if(last<n&&rank[last]+1<n){
         int v=priority[rank[last]+1];
         if(left[v]&&!deg[v]&&Lo[v]<=t&&Hi[v]<=cutoff)use=v;
       }
       if(use<0)for(int j:priority)if(left[j]&&!deg[j]&&Lo[j]<=t&&Hi[j]<=cutoff){use=j;break;}
       if(use<0)return {};
       result.push_back(use);left.reset(use);--due[Hi[use]];
       last=use;for(int x:post[use])--deg[x];
    }
    return result;
 }
 void precompute(){
   Seq v=topo;
   stable_sort(v.begin(),v.end(),[](int i,int j){return flip(job[i],job[j])>0;});
   take(enforce(v));
   // Group both endpoints into a consecutive ordered block. Compare
   // to the cheapest pairwise bill before grouping, ignoring other constraints.
   int pos[Max];for(int i=0;i<n;i++)pos[v[i]]=i;
   I64 O[Max+1]{},P[Max+1]{};
   for(int i=0;i<n;i++)O[i+1]=O[i]+job[v[i]].tok,P[i+1]=P[i]+job[v[i]].fee;
   auto area=[&](Load s,int l,int r){return (O[r]-O[l])*s.fee-(P[r]-P[l])*s.tok;};
   for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
       int x=v[i],y=v[j],a=i+1,b=j;
       Load z=job[x]+job[y];
       while(a<b){int m=(a+b)/2;if(flip(job[v[m]],z)>0)a=m+1;else b=m;}
       I64 c=area(job[x],i+1,a)-area(job[y],a,j);
       assert(c>=0);fee[x][y]=c*invB;fee[y][x]=(c+flip(job[x],job[y]))*invB;
   }
   for(int i=0;i<n;i++){
      fee[i][n]=area(job[i],pos[i]+1,n)*invB;
      fee[n][i]=-area(job[i],0,pos[i])*invB;
   }
 }
 using Move=tuple<double,int,int>;
 void loop(double mult,int round){
   double H=best.empty()?Q+85000.*(n-1):Q+eval(best).arcs.gain;
   auto score=[&](int i,int j){return value[i][j];};
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      double w=H*(mult*fee[i][j]+arc[i][j].risk/500000.)-arc[i][j].gain;
      if(i==j||(j<n&&i<n&&(preds[i][j]||Hi[i]+1<Lo[j]||Lo[i]>=Hi[j]||(succs[i]&preds[j]).any()))||
         (i==n&&Lo[j]>0)||(j==n&&Hi[i]<n-1))w=1e15;
      value[i][j]=w;table.cost[j][i]=w;
   }
   ap=Matching{};
   if(!ap.init(table,n+1))return;
   Seq p(ap.row,ap.row+n+1);
   ++nr;
   Union groups(n+1);for(int i=0;i<=n;i++)groups.merge(i,p[i]);
   vector<Move> edges;
   for(int i=0;i<=n;i++)for(int j=i+1;j<=n;j++){
      if(groups.root(i)==groups.root(j))continue;
      double x=score(i,p[j])+score(j,p[i])-score(i,p[i])-score(j,p[j]);
      edges.emplace_back(x,i,j);
   }
   sort(edges.begin(),edges.end());
   vector<Switch> pool;
   bitset<Max>locked;
   for(auto [w,i,j]:edges)if(!locked[i]&&!locked[j]&&groups.merge(i,j)){
      pool.emplace_back(i,j);locked[i]=locked[j]=true;
      if(groups.parts==1)break;
   }
   if(groups.parts>1)return;
   Seq seed=p;
   for(auto [x,y]:pool)swap(seed[x],seed[y]);
   auto evaluate=[&](const Seq&s){
      if(s.empty())return;
      Seq path;int i=n;
      for(int k=0;k<n;k++){i=s[i];assert(i<n);path.push_back(i);}
      assert(s[i]==n);++tours;take(enforce(path));
   };
   evaluate(seed);
   for(int k=0;k<round;k++){
      int a=rng()%(n+1),b=rng()%(n+1);
      if(a==b)continue;
      swap(seed[a],seed[b]);pool={{a,b}};locked.reset();locked[a]=locked[b]=true;
      Seq order(n+1);iota(order.begin(),order.end(),0);
      shuffle(order.begin(),order.end(),rng);
      for(int i:order)if(!locked[i]){
         int t=-1;double low=1e80;
         for(int j=0;j<=n;j++)if(!locked[j]&&j!=i){
            double loss=score(i,seed[j])+score(j,seed[i])-score(i,seed[i])-score(j,seed[j]);
            if(loss<low)low=loss,t=j;
         }
         if(t>=0){pool.emplace_back(i,t);locked[t]=locked[i]=true;}
      }
      seed=connect(seed,pool,score);assert(!seed.empty());
      evaluate(seed);
   }
 }
};
int main(){
 AstraTextReader input;if(!input.load()||!input.finish()||n<2)return 2;
 auto y=make_unique<Exchange>();y->precompute();
 for(double c:{1.,.25,4.,.0625,16.,64.})y->loop(c,4);
 cerr<<"match "<<y->nr<<" tours "<<y->tours<<" legal "<<y->legal<<" paid "<<y->paid<<" changes "<<y->changes<<" time "<<sec()<<"\n";
 if(y->best.empty())return 3;
 for(int x:y->best)cout<<x+1<<' ';cout<<'\n';
}
