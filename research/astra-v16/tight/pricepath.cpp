// Offline primal decoder using typed arc membership prices. Requires the instance
// and a separately trained price table. Does not read a witness route.
#include "ledger.hpp"
using Hash=uint64_t;
using Mask=bitset<Max>;
struct Ticket{int pos,parent,group;L inc;};
struct State{Mask used; Hash h; L spent,raw; int end; L extra=0; Load sums={};};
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
    int u=order[t];rankOf[u]=t;key[t]=rng();lo[u]=rev?n-1-Hi[u]:Lo[u];hi[u]=rev?n-1-Lo[u]:Hi[u];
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
#ifdef COLLECT
struct Reach{Hash u;int v;L paid;};
vector<Reach> reach[Max];Hash full=0;
void union_graph(double until);
#endif
void wave(bool rev,int width,double change,double price,double until){
 tables(rev);
#ifdef COLLECT
 full=0;Load sum;for(int i=0;i<n;i++)full^=key[i],sum=sum+job[i];
#endif
 vector<State> front{{{},0,0,0,n}},next;
 vector<Ticket> history;history.reserve(n*width+1);
 vector<int> first(n+1);history.push_back({n,-1,-1,0});
 unordered_map<Hash,int> index;
 index[0]=0;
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
        if(floorCost+sp>capB+(capB-floorCost))continue;
        L raw=s.raw+c+left+right;
        if(raw<s.raw)throw logic_error("negative regret");
        double keyval=raw+(s.extra+anchor[j])+adjust*sp+price*(late-(rankOf[j]<=t?stale[j][t+1]:0));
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
     next.push_back({p.used,r.h,r.spent,r.raw,r.head,p.extra+anchor[r.head],p.sums+job[r.head]});
#ifdef COLLECT
     int j=r.head;L paid=r.spent-p.spent;
     if(rev){
       paid=pen[0][j]+flip(job[j],sum-p.sums)-paid;
       // pen[0] in the reverse direction is the sum of negative-side charges.
       paid-=flip(job[j],sum);
       reach[n-1-t].push_back({full^r.h,j,paid});
     }else reach[t].push_back({p.h,j,paid});
     ensure(paid>=0,"reverse exposure");
#endif
     history.push_back({r.head,index.at(front[r.parent].h),-1,r.spent-front[r.parent].spent});
     if(int(next.size())==width)break;
   }
   if(next.empty())return;
   first[t+1]=history.size()-next.size();
   index.clear();
   for(int i=0;i<int(next.size());i++){
      int id=first[t+1]+i;
      auto [it,ok]=index.emplace(next[i].h,id);
      if(!ok){history[id].group=it->second;it->second=id;}
   }
   front.swap(next);
 }
#ifdef COLLECT
}
void union_graph(double until){
 bool rev=false;
 vector<Ticket> history;history.push_back({n,-1,-1,0});
 vector<int> first(n+1);
 unordered_map<Hash,int> prev,now;prev[0]=0;
 for(int t=0;t<n;t++){
    auto &group=reach[t];now.clear();
    first[t+1]=history.size();
    sort(group.begin(),group.end(),[](const Reach&x,const Reach&y){return tie(x.u,x.v)<tie(y.u,y.v);});
    for(int i=0;i<(int)group.size();i++){
       auto [parent,y,paid]=group[i];
       if(i&&group[i-1].u==parent&&group[i-1].v==y){
         ensure(group[i-1].paid==paid,"reverse price");continue;
       }
       auto it=prev.find(parent);if(it==prev.end())continue;
       Hash h=parent^key[y];int id=history.size();
       auto [jt,fresh]=now.emplace(h,id);
       history.push_back({y,it->second,fresh?-1:jt->second,paid});jt->second=id;
    }
    vector<Reach>().swap(group);
    prev.swap(now);
    if(prev.empty())return;
 }
 // Discard dead ends before the repeated scalar solves.
 vector<unsigned char> active(history.size(),0);
 vector<int> id(history.size(),-1);
 for(int i=first[n];i<(int)history.size();i++)active[i]=1;
 for(int i=int(history.size())-1;i>0;i--)if(active[i]){
    for(int p=history[i].parent;p>=0;p=history[p].group)active[p]=1;
 }
 int count=0;
 for(int i=0;i<int(history.size());i++)if(active[i])id[i]=count++;
 for(int i=0;i<int(history.size());i++)if(active[i]){
    auto &a=history[i];
    if(a.parent>=0)a.parent=id[a.parent];
    if(a.group>=0)a.group=id[a.group];
    history[id[i]]=a;
 }
 for(int t=0;t<=n;t++){
    while(first[t]<int(history.size())&&!active[first[t]])first[t]++;
    first[t]=id[first[t]];
 }
 cerr<<"live="<<count<<" all="<<history.size()<<" ";
 history.resize(count);
#endif
 struct Path{double f; L delta; int par;};
 vector<Path>d(history.size());
 double h=double(H),vr=h/500000.;
 auto opt=[&](double price){
    double vc=price*(h/capB);
    for(int id=1;id<(int)history.size();id++){
      auto q=history[id];int at=-1;double avg=-1.e50;
      for(int j=q.parent;j>=0;j=history[j].group){
        int x=history[j].pos;
        Link e=rev?arc[q.pos][x]:arc[x][q.pos];
        double z=d[j].f+e.gain-e.risk*vr;
        if(z>avg)at=j,avg=z;
      }
      d[id]={avg-q.inc*vc,d[at].delta+q.inc,at};
    }
    int last=first[n],valid=-1;
    for(int i=last;i<int(history.size());i++){
      if(d[i].f>d[last].f)last=i;
      if(floorCost+d[i].delta>capB)continue;
      if(valid<0||d[i].f+d[i].delta*(vc-h/capB)>d[valid].f+d[valid].delta*(vc-h/capB))valid=i;
    }
    if(valid>=0){
       Seq cand(n);int j=valid;
       for(int u=n-1;u>=0;u--){cand[rev?n-1-u:u]=history[j].pos;j=d[j].par;}
       auto v=eval(cand);
       ensure(v.bill==floorCost+d[valid].delta&&v.bill<=capB,"bill inconsistency");
       double pts=100.*(Q+v.arcs.gain)/(Q+100000.*(n-1))*exp(-v.arcs.risk/500000.-double(v.bill)/capB);
       if(pts>best)best=pts,path=cand;
    }
    return d[last].delta+floorCost<=capB;
 };
 double lb=1,ub=double(mu)/M;
 while(sec()<until-.02&&!opt(ub)&&ub<=64)lb=ub,ub*=2;
 for(int b=0;b<9&&sec()<until-.02;b++){double x=(lb+ub)/2;if(opt(x))ub=x;else lb=x;}
#ifdef SETTLE
 if(sec()>=until-.03)return;
 opt(ub);
 #include "settle.inc"
#endif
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
  if(argc>=5){
    ifstream pricefile(argv[4]);string line;getline(pricefile,line);
    double scaling=argc>=6?stod(argv[5]):1.;
    for(int j=0;j<=n;j++){
      L x,y;pricefile>>x>>y;ensure(pricefile&&abs(scaling)<=10&&x>=0&&y>=0&&x+y<=10000000,"node prices");
      anchor[j]=int(round((x+y)*scaling));
    }
  }
  for(auto [chg,late]:vector<pair<double,double>>{{0.,.7},{1.,1.},{-2.,1.4},{3.,0.}}){
   for(int rev=0;rev<=1;rev++){
    if(sec()>=stop)break;
    #ifdef COLLECT
    wave(rev,width,chg,late,stop-.75);
#else
    wave(rev,width,chg,late,stop);
#endif
    cerr<<rev<<" "<<chg<<" "<<late<<" "<<setprecision(12)<<best<<" "<<trials<<" "<<sec()<<"\n";
   }
  }
#ifdef COLLECT
  union_graph(stop);
  cerr<<"final="<<best<<" "<<sec()<<"\n";
#endif
  if(path.empty())return 3;
  for(int i:path)cout<<i+1<<" ";cout<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
