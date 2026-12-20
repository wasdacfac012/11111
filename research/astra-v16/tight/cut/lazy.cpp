// Discrepancy search with exact residual assignment sensitivity.
// Does not prune by floating scores. Heap and wall caps truncate the tree.
#include "model.hpp"
#include "positions.hpp"
#include "capacity.hpp"
#ifdef STARTER
#include "starter.hpp"
#endif
using namespace capacity;
Model model;
struct Prefix{
 Bits set;
 Seq path;
 L spent=0,ds=0,zs=0,flow=0;
 double raw=0;
 int tail()const{return path.empty()?n:path.back();}
};
long long nodes=0,leaves=0,holes=0,repaired=0;
long long restored=0,carried=0;
struct Quotes{
 L remain[Max]{},cost[Max][Max],u[Max],v[Max],dist[Max],value=0;
 int col[Max],row[Max],next[Max],x=-1;
 bool slot=false;
 IV active;
 void init(bool time){
    slot=time;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
       double c=slot?slots.ell[j][i]:slots.contact[i][j]-slots.a[i]-slots.b[j];
       cost[i][j]=L(clamp(floor(c),0.,1.e12));
    }
 }
 void recover(const Prefix&p){
   IV rows,cols,both;const Travel&t=slot?timetable:road;
   int inv[Max],level=p.path.size();
   for(int j=0;j<=n;++j)inv[t.root[j]]=j;
   for(int i=0;i<=n;++i){
      bool liveRow=(i<n&&!p.set[i])||(!slot&&i==p.tail());
      int j=inv[i];
      bool liveCol=slot?(j<n&&j>=level):(j==n||!p.set[j]);
      if(liveRow&&liveCol)both.push_back(i);
      else if(liveRow)rows.push_back(i);
      else if(liveCol)cols.push_back(i);
   }
   int k=rows.size();assert(k==int(cols.size()));
   rows.insert(rows.end(),both.begin(),both.end());cols.insert(cols.end(),both.begin(),both.end());
   for(auto&j:cols)j=inv[j];
   if(slot)swap(rows,cols);
   int m=rows.size();Mat w(m,VL(m));
   for(int i=0;i<m;i++)for(int j=0;j<m;j++)w[i][j]=cost[rows[i]][cols[j]];
   Assignment z(0);auto f=restore(w,k,&z);
   holes+=k;repaired+=k-f.kept;value=f.answer;
   active=rows;
   for(int i=0;i<m;i++){
      int a=rows[i],b=cols[z.col[i]];col[a]=b;row[b]=a;
      u[a]=z.u[i];v[b]=z.v[z.col[i]];
   }
 }
 void fill(const Prefix&p,bool reset){
   if(reset)recover(p);
   x=slot?int(p.path.size()):p.tail();
   assert(find(active.begin(),active.end(),x)!=active.end());
   IV q=active;for(int i:q)dist[i]=INF;dist[x]=0;
   while(!q.empty()){
      auto it=min_element(q.begin(),q.end(),[&](int i,int j){return dist[i]<dist[j];});
      int a=*it;*it=q.back();q.pop_back();int j=col[a];
      for(int r:q){
         L z=cost[r][j]-u[r]-v[j];assert(z>=0);
         if(dist[a]+z<dist[r])dist[r]=dist[a]+z,next[r]=a;
      }
   }
   for(int i:active){
      int y=col[i];remain[y]=value-u[x]-v[y]+dist[i];
#ifdef VERIFY_QUOTES
      int m=active.size();
      if(m<=10){
         Mat sub;
         for(int a:active)if(a!=x){
            VL r;for(int b:active)if(col[b]!=y)r.push_back(cost[a][col[b]]);
            sub.push_back(move(r));
         }
         Assignment check(m-1);check.solve(sub);assert(check.value(sub)==remain[y]);
      }
#endif
   }
 }
 void force(int y){
   int b=row[y];L h=dist[b];
   for(int i:active){L z=min(h,dist[i]);u[i]+=z;v[col[i]]-=z;}
   while(b!=x){
      int q=next[b];col[b]=col[q];row[col[b]]=b;b=q;
   }
   auto it=find(active.begin(),active.end(),x);*it=active.back();active.pop_back();
   value=remain[y];
   L sum=0;
   for(int i:active){sum+=cost[i][col[i]];assert(cost[i][col[i]]==u[i]+v[col[i]]);}
   assert(sum==value);
 }
} arcQuote,slotsQuote;
struct Move{double key,raw;L spent;int y;};
struct Branch{Prefix p;vector<Move>list;};
struct Compare{
 bool operator()(const shared_ptr<Branch>&a,const shared_ptr<Branch>&b)const{
   return a->list.back().key>b->list.back().key;
 }
};
priority_queue<shared_ptr<Branch>,vector<shared_ptr<Branch>>,Compare> heap;
long long queued=0;
double best=-1;
Seq answer;
void judge(const Seq&p){
  auto s=eval(p);if(s.bill>capB)return;
  double v=100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-s.bill*invB-s.arcs.risk/500000.);
  if(v>best)best=v,answer=p;
}
shared_ptr<Branch> expand(Prefix p,bool reset){
 auto&m=model;int x=p.tail(),t=p.path.size();++nodes;
 Bits ready,due;
 for(int y=0;y<n;y++)if(!p.set[y]){
    if(Lo[y]<=t&&Hi[y]>=t&&(preds[y]&~p.set).none())ready.set(y);
    if(Hi[y]<=t)due.set(y);
 }
 if(due.count()>1)return {};
 if(due.any())ready&=due;
 if(ready.none())return {};
 arcQuote.fill(p,reset);slotsQuote.fill(p,reset);if(reset)++restored;else ++carried;
 auto branch=make_shared<Branch>();auto&list=branch->list;
 for(int y=ready._Find_first();y<n;y=ready._Find_next(y)){
    if(m.floorQ[x][y]==INF)continue;
    L spent=p.spent+m.D[y]*(p.flow+m.E[y]-m.mandatory[y]);
    for(int z=0;z<n;z++)if(!p.set[z])spent+=m.inv[y][z];
    if(spent+m.minBill>capB*ScaleF)continue;
    L pay=p.ds*(m.Y[x]+m.Y[y])+p.zs*(m.D[x]+m.D[y]);
    double real=arc[x][y].risk*(m.H/500000.)-arc[x][y].gain+m.alpha*pay
                -m.u[x]-m.v[y]-slots.a[x]-slots.b[y]-slots.phi[y]-slots.clock[t];
    double raw=p.raw+real;
    list.push_back({raw+arcQuote.remain[y]+slotsQuote.remain[y]+.5*slots.leaving[y][t],raw,spent,y});
 }
 if(list.empty())return {};
 sort(list.begin(),list.end(),[](auto a,auto b){return a.key>b.key;});
 queued+=list.size();branch->p=move(p);return branch;
}
void search(double until){
 arcQuote.init(false);slotsQuote.init(true);auto q=expand(Prefix{},true);
 while((q||!heap.empty())&&sec()<until&&queued<=240000&&heap.size()<=6500){
   bool reset=!q;if(!q){q=heap.top();heap.pop();}
   Prefix p=q->p;Move a=q->list.back();q->list.pop_back();--queued;
   if(!q->list.empty())heap.push(q);
   int y=a.y;p.raw=a.raw;p.spent=a.spent;p.path.push_back(y);p.set.set(y);
   p.ds+=model.D[y];p.zs+=model.E[y]-ScaleF*job[y].fee;p.flow+=model.E[y];
   if(int(p.path.size())==n){
      auto s=eval(p.path);assert(s.bill<=capB&&ScaleF*s.bill==p.spent+model.minBill);
      ++leaves;judge(p.path);q.reset();
   }else{
      if(!reset){arcQuote.force(y);slotsQuote.force(y);}
      q=expand(move(p),reset);
   }
 }
}
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 double until=argc>1?stod(argv[1]):3.7;
 auto&m=model;m.init(true);
 Seq seed;Bits used;
 for(int t=0;t<n;t++){
    int y=-1;
    for(int i=0;i<n;i++)if(!used[i]&&Lo[i]<=t&&Hi[i]>=t&&(preds[i]&~used).none()&&(y<0||Hi[i]<Hi[y]))y=i;
    if(y<0)break;seed.push_back(y);used.set(y);
 }
 judge(seed);
#ifdef STARTER
 judge(cheapOrder(m,false));judge(cheapOrder(m,true));
#endif
 double h=Q;
 for(int i=0;i<n;++i){
   int mx=0;for(int j=0;j<n;++j)mx=max(mx,arc[i][j].gain);
   h+=.92*mx;
 }
 m.learn(max(1.,h),double(m.minBill)/(ScaleF*capB)>.988?14.:1.,0);
 slots.init(m,10);
 vector<Position::Data>().swap(slots.liftedCosts);
 search(until);
 cerr<<setprecision(13)<<"nodes "<<nodes<<" leaves "<<leaves<<" queued "<<queued<<" defects "<<holes<<" augment "<<repaired<<" restored "<<restored<<" carried "<<carried<<" score "<<best<<" sec "<<sec()<<"\n";
 for(int x:answer)cout<<x+1<<" ";cout<<"\n";return answer.empty()?3:0;
}
