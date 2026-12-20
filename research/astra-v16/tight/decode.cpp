// Offline primal decoder using typed arc membership prices. Requires the instance
// and a separately trained price table. Does not read a witness route.
#include "ledger.hpp"
using Hash=uint64_t;
using Mask=bitset<Max>;
struct Ticket{int pos,parent;};
struct State{Mask used; Hash h; L spent,raw; int end;};
struct Option{
  double key; Hash h; L spent,raw; int parent,head;
  bool operator<(const Option &v) const {return key<v.key;}
};
struct Letter{int y; L base;};
L sleft[Max][Max],sright[Max][Max],pen[Max][Max];
L pleft[Max][Max],pright[Max][Max],pip[Max][Max];
int order[Max],rankOf[Max],lo[Max],hi[Max];
L stale[Max][Max],floorCost;
Hash key[Max];
Mask need[Max],due[Max],target[Max];
vector<Letter> option[Max];
double best=-1;
Seq path;
long long trials=0;
void tables(bool rev){
  mt19937_64 rng(9527841);
  iota(order,order+n,0);
  stable_sort(order,order+n,[&](int i,int j){return rev?flip(job[i],job[j])<0:flip(job[i],job[j])>0;});
  floorCost=fixedBill;
  for(int t=0;t<n;t++){
    int u=order[t];rankOf[u]=t;key[u]=rng();lo[u]=rev?n-1-Hi[u]:Lo[u];hi[u]=rev?n-1-Lo[u]:Hi[u];
    need[u]=rev?after[u]:must[u];
    for(int i=0;i<t;i++)floorCost+=rev?job[u].tok*job[order[i]].fee:job[order[i]].tok*job[u].fee;
  }
  for(int i=0;i<=n;i++){
    option[i].clear();target[i].reset();due[i].reset();
    for(int t=0;t<n;t++){
      int x=order[t];
      if(t<i)target[i].set(x);
      if(hi[x]<=i)due[i].set(x);
      pleft[i][x]=rev?-b[i][x]:a[i][x];pright[i][x]=rev?-a[i][x]:b[i][x];
      pip[i][x]=i==n?0:max(0LL,rev?flip(job[i],job[x]):-flip(job[i],job[x]));
      sleft[t+1][i]=sleft[t][i]+pleft[i][x];
      sright[t+1][i]=sright[t][i]+pright[i][x];
    }
    pen[n][i]=0;
    for(int t=n-1;t>=0;t--)pen[t][i]=pen[t+1][i]+pip[i][order[t]];
  }
  for(int i=0;i<=n;i++){
    for(const Arc&e:out[i]){
      int j=e.y,x=rev?j:i,y=rev?i:j;
      if(y==n)continue;
      L c=-U[i]-V[j]-upward(Z(T)*arc[i][j].gain,H)+20000LL*arc[i][j].risk;
      if(rev)c-=sleft[n][x]+sright[n][y];
      option[x].push_back({y,c});
    }
  }
  // Mandatory-left losses of unseen tasks under the nominal Smith prefix.
  for(int i=0;i<n;i++){
    fill(stale[i],stale[i]+n+1,1000000LL);
    for(auto [j,c]:option[i]){
      L r=rev?red[j][i]:red[i][j];
      for(int t=0;t<=n;t++){
        stale[i][t]=min(stale[i][t],r);
        if(t==n)break;
        int x=order[t];
        if(x!=i&&x!=j)r+=max(0LL,pleft[i][x]+pright[j][x]);
      }
    }
  }
}
void wave(bool rev,int width,double change,double price,double until){
 tables(rev);
 vector<State> front{{{},0,0,0,n}},next;
 vector<Ticket> history;history.reserve(n*width);
 vector<Option> all;
 int delta[Max],sign[Max];
 double adjust=T*change/double(capB);
 for(int t=0;t<n;t++){
   all.clear();
   if(sec()>until)return;
   for(int w=0;w<(int)front.size();w++){
      auto &s=front[w]; int h=s.end;
      Mask diff=target[t]^s.used,forced=due[t]&~s.used;
      if(forced.count()>1)continue;
      int required=forced._Find_first();
      int nz=0;L left=sleft[t][h],late=0;
      for(int x=diff._Find_first();x<n;x=diff._Find_next(x)){
        int sg=s.used[x]?1:-1;
        left+=sg*pleft[h][x];delta[nz]=x;sign[nz++]=sg;
        if(sg<0)late+=stale[x][t+1];
      }
      if(!s.used[order[t]])late+=stale[order[t]][t+1];
      for(auto [j,c]:option[h]){
        if(s.used[j]||lo[j]>t||hi[j]<t||(required<n&&required!=j)||(need[j]&~s.used).any())continue;
        ++trials;
        L right=sright[t][j],sp=s.spent+pen[t][j];
        for(int p=0;p<nz;p++){
          right+=sign[p]*pright[j][delta[p]];
          sp-=sign[p]*pip[j][delta[p]];
        }
        if(floorCost+sp>capB)continue;
        L raw=s.raw+c+left+right;
        if(raw<s.raw)throw logic_error("negative regret");
        double keyval=raw+adjust*sp+price*(late-(rankOf[j]<=t?stale[j][t+1]:0));
        all.push_back({keyval,s.h^key[j],sp,raw,w,j});
      }
   }
   if(all.empty())return;
   int keep=min<int>(all.size(),width*2);
   if(keep<(int)all.size())nth_element(all.begin(),all.begin()+keep,all.end());
   sort(all.begin(),all.begin()+keep);
   unordered_set<Hash> used;used.reserve(2*width);
   next.clear();
   for(int e=0;e<keep;e++){
     auto &r=all[e];if(!used.insert(r.h+key[r.head]).second)continue;
     auto p=front[r.parent];p.used.set(r.head);
     next.push_back({p.used,r.h,r.spent,r.raw,r.head});
     history.push_back({r.head,r.parent});
     if(int(next.size())==width)break;
   }
   if(next.empty())return;
   history.resize((t+1)*width);
   front.swap(next);
 }
 for(int w=0;w<(int)front.size();w++){
    Seq cand(n);int idx=w;
    for(int t=n-1;t>=0;t--){
      auto z=history[t*width+idx];cand[rev?n-1-t:t]=z.pos;idx=z.parent;
    }
    auto v=eval(cand);
    ensure(v.bill==floorCost+front[w].spent&&v.bill<=capB,"bill inconsistency");
    double pts=100.*(Q+v.arcs.gain)/(Q+100000.*(n-1))*exp(-v.arcs.risk/500000.-double(v.bill)/capB);
    if(pts>best){best=pts;path=cand;}
 }
}
int main(int argc,char**argv){
 try{
  ensure(argc>=2,"usage: decode adaptive.nums [width] [time] < input");
  AstraTextReader rd;ensure(rd.load()&&rd.finish(),"input");
  k=1;lim=4000000;
  ifstream f(argv[1]);readPrices(f);
  int width=argc>=3?stoi(argv[2]):1600;
  double stop=argc>=4?stod(argv[3]):3.91;
  ensure(width>0&&width<=4200,"width");
  for(auto [chg,late]:vector<pair<double,double>>{{0.,.7},{1.,1.},{-2.,1.4},{3.,0.},{-.8,.35},{-4.,1.5},{6.,.9}}){
   for(int rev=0;rev<=1;rev++){
    if(sec()>=stop)break;
    wave(rev,width,chg,late,stop);
    cerr<<rev<<" "<<chg<<" "<<late<<" "<<setprecision(12)<<best<<" "<<trials<<" "<<sec()<<"\n";
   }
  }
  if(path.empty())return 3;
  for(int i:path)cout<<i+1<<" ";cout<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
