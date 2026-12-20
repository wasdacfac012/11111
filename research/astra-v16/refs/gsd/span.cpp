// The same parser and AP price checks, but reverse enumeration of spans.
// No training, no optimizer output values are trusted.
// Adapted from this project's tight/check.cpp. Every finite lower bound
// originates from integer certificate checks, not solver output.
#include "../../tight/ledger.hpp"
#define GSD_LIBRARY
namespace assigned {
#include "gsd.cpp"
}
struct Item {int root;L cost;array<unsigned short,K> word;};
vector<Item> items;

unordered_map<uint64_t,int> price;
vector<pair<int,const Arc*>> reverseEdges[Max];
int phi[Max],vis[Max],minima[Max],order[K+1],rad;
long long trials=0,leaves=0;
struct Layer{int onLeft[Max],onRight[Max];} frames[K+1];
void backwards(int depth,int fixedCost,int uncertified){
  if(depth==k){
    int root=order[k];
    ++leaves;
    uint64_t u=0,v=0;
    for(int t=k;t>=1;--t){
      u=u*1000003u+order[t]+1;v=v*1000003u+order[t-1]+1;
    }
    ensure(price.count(u)&&price.count(v),"missing context");
    L exact=fixedCost;
    for(int t=0;t<n;t++)exact+=min(frames[depth].onLeft[t],frames[depth].onRight[t]);
    ensure(exact<lim,"threshold");
    exact+=uncertified+price.at(u)-price.at(v);
    minima[root]=int(min(L(minima[root]),exact));
    ensure(items.size()<300000,"span cap");
    items.push_back({root,exact,{}});
    for(int d=1;d<=k;++d)items.back().word[d-1]=order[k-d];
    return;
  }
  int to=order[depth];const auto&prev=frames[depth];auto&f=frames[depth+1];
  for(auto [from,arc]:reverseEdges[to]){
    if(vis[from])continue;
    int cost=fixedCost+arc->c+anchor[to];if(cost>=lim)continue;
    ++trials;
    L lower=cost;
    for(int t=0;t<n;t++){
      f.onLeft[t]=prev.onLeft[t]+arc->left[t];
      f.onRight[t]=prev.onRight[t]+arc->right[t];
      lower+=min(f.onLeft[t],f.onRight[t]);
    }
    if(lower>=lim)continue;
    if(from==n){
      cost=int(lower);
      fill_n(f.onLeft,n,0);fill_n(f.onRight,n,lim);
    }else{
      cost+=f.onLeft[from];
      f.onLeft[from]=lim;f.onRight[from]=0;
    }
    order[depth+1]=from;vis[from]=1;
    backwards(depth+1,cost,uncertified+phi[to]);
    vis[from]=0;
  }
}
int main(int argc,char**argv){
 try{
   ensure(argc>=3,"usage: check adaptive.nums <proof.cert> < instance.in");
   AstraTextReader rd;ensure(rd.load()&&rd.finish(),"input");
   ifstream f(argv[1]),cert(argv[2]);
   L claim;int m;
   cert>>k>>lim>>rad>>claim>>m;
   ensure(cert&&k>0&&k<=K&&k<n&&lim>0&&lim<=10000000&&rad>=0&&rad<=lim/2&&m>=0&&m<=600000,"header");
   readPrices(f);
   for(int i=0;i<=n;i++){
     cert>>anchor[i]>>phi[i];
     ensure(cert&&anchor[i]>=0&&anchor[i]<=lim&&phi[i]>=0&&phi[i]<=lim,"visit cost");
     minima[i]=lim-2*rad;
     for(const auto&e:out[i])reverseEdges[e.y].push_back({i,&e});
   }
   for(int j=0;j<m;j++){
     uint64_t code;int v;cert>>code>>v;
     ensure(cert&&v>=-rad&&v<=rad&&price.emplace(code,v).second,"span potential");
   }
   string extra;ensure(!(cert>>extra),"trailing text");
   L total=0;
   for(int end=0;end<=n;end++){
     order[0]=end;vis[end]=1;backwards(0,0,0);vis[end]=0;
     total-=L(k)*(anchor[end]+phi[end]);
   }
   for(int i=0;i<=n;i++)total+=minima[i];
   ensure(total==claim,"mismatched integer score");
   assigned::Graph g(n);
   for(int i=0;i<n;++i){g.pre[i]=must[i];g.lo[i]=Lo[i];g.hi[i]=Hi[i];}
   g.setup();
   L ub=base+ap;
   const int N=n+1;
   cout<<"n,k,spans,mode,step,offset,assignment,conflict,total,upper,cpu_wall\n";
   auto report=[&](string kind,int step,int t,L extra,L cut){
      L z=total+extra+cut;
      L units=z/k-(z%k<0);
      cout<<n<<','<<k<<','<<leaves<<','<<kind<<','<<step<<','<<t<<','<<extra<<','<<cut<<','<<z<<','
          <<exact::show(exact::ub(H,ub-units))<<','<<sec()<<"\n";
   };
   report("base",0,0,0,0);
   vector<L> start,defaultCost;
   for(const auto& it:items)start.push_back(it.cost-minima[it.root]);
   for(int i=0;i<N;++i)defaultCost.push_back(lim-2*rad-minima[i]);
   vector<int> mate;
   L best=0;int arg=1;
   for(int t=1;t<=k;++t){
      assigned::Matrix d(N);
      for(int i=0;i<N;++i)d[i].assign(N,defaultCost[i]),d[i][i]=assigned::INF;
      for(size_t j=0;j<items.size();++j){
         int i=items[j].root,h=items[j].word[t-1];d[i][h]=min(d[i][h],start[j]);
      }
      L extra=g.minAssign(d,mate,&g.initial),cut=0;
      if(t==1)cut=g.lift(3).value;
      if(extra>best)best=extra,arg=t;
      report("single",1,t,extra,cut);
   }
   for(int pass=0;pass<2;++pass){
      vector<L> cost=start,def=defaultCost;
      L added=0;
      for(int step=1;step<=k;++step){
         int t=pass==0? k-step+1 : (arg-1+step-1)%k+1;
         assigned::Matrix d(N);
         for(int i=0;i<N;++i)d[i].assign(N,def[i]),d[i][i]=assigned::INF;
         for(size_t j=0;j<items.size();++j){
            int i=items[j].root,h=items[j].word[t-1];d[i][h]=min(d[i][h],cost[j]);
         }
         added+=g.minAssign(d,mate,&g.initial);
         L cut=t==1?g.lift(3).value:0;
         report(pass==0?"reverse":"rotate",step,t,added,cut);
         for(size_t j=0;j<items.size();++j){
            int i=items[j].root,h=items[j].word[t-1];
            cost[j]+=g.initial[i][h]-d[i][h];ensure(cost[j]>=0,"negative item");
         }
         for(int i=0;i<N;++i){
            L inc=assigned::INF;
            for(int j=0;j<N;++j)if(i!=j)inc=min(inc,g.initial[i][j]-d[i][j]);
            def[i]+=inc;ensure(def[i]>=0,"negative residual");
         }
      }
   }
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
