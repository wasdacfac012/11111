// The same parser and AP price checks, but reverse enumeration of spans.
// No training, no optimizer output values are trusted.
#include "ledger.hpp"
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
   cout<<n<<" "<<Q<<" "<<k<<" "<<lim<<" "<<H<<" "<<mu<<" "<<base+ap<<" "<<total<<" "<<leaves<<" "<<trials<<" "<<exact::show(exact::ub(H,base+ap-total/k))<<" "<<sec()<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
