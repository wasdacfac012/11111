// Discrepancy search with exact residual assignment sensitivity.
// Does not prune by floating scores. Heap and wall caps truncate the tree.
#include "model.hpp"
#include "positions.hpp"
#include "capacity.hpp"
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
struct Quotes{
 L remain[Max]{};
 void fill(const Prefix&p,bool slot){
   IV rows,cols,both;const Travel&t=slot?timetable:road;
   int inv[Max],level=p.path.size();
   for(int j=0;j<=n;++j)inv[t.root[j]]=j;
   for(int i=0;i<=n;++i){
      bool row=(i<n&&!p.set[i])||(!slot&&i==p.tail());
      int j=inv[i];
      bool col=slot?(j<n&&j>=level):(j==n||!p.set[j]);
      if(row&&col)both.push_back(i);
      else if(row)rows.push_back(i);
      else if(col)cols.push_back(i);
   }
   int k=rows.size();assert(k==int(cols.size()));
   rows.insert(rows.end(),both.begin(),both.end());cols.insert(cols.end(),both.begin(),both.end());
   int m=rows.size();Mat w(m,VL(m));int x=-1;
   for(int i=0;i<m;i++)for(int j=0;j<m;j++){
       int a=rows[i],b=inv[cols[j]];
       double c=slot?slots.ell[a][b]:slots.contact[a][b]-slots.a[a]-slots.b[b];
       w[slot?j:i][slot?i:j]=L(clamp(floor(c),0.,1.e12));
       if(slot?b==level:a==p.tail())x=slot?j:i;
   }
   assert(x>=0);
   Assignment z(0);auto f=restore(w,k,&z);
   holes+=k;repaired+=k-f.kept;
   VL d(m,INF);d[x]=0;IV q(m);iota(q.begin(),q.end(),0);
   while(q.size()){
      auto it=min_element(q.begin(),q.end(),[&](int i,int j){return d[i]<d[j];});
      int u=*it;*it=q.back();q.pop_back();
      int j=z.col[u];
      for(int v:q)d[v]=min(d[v],d[u]+w[v][j]-z.u[v]-z.v[j]);
   }
   for(int j=0;j<m;j++){
      int y=slot?rows[j]:inv[cols[j]];
      remain[y]=f.answer-z.u[x]-z.v[j]+d[z.row[j]];
#ifdef VERIFY_QUOTES
      if(m<=10){
         Mat q(m-1,VL(m-1));
         for(int a=0;a<m;a++)for(int b=0;b<m;b++)if(a!=x&&b!=j)q[a-(a>x)][b-(b>j)]=w[a][b];
         Assignment check(m-1);check.solve(q);assert(check.value(q)==remain[y]);
      }
#endif
   }
 }
};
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
shared_ptr<Branch> expand(Prefix p){
 auto&m=model;int x=p.tail(),t=p.path.size();++nodes;
 Bits ready,due;
 for(int y=0;y<n;y++)if(!p.set[y]){
    if(Lo[y]<=t&&Hi[y]>=t&&(preds[y]&~p.set).none())ready.set(y);
    if(Hi[y]<=t)due.set(y);
 }
 if(due.count()>1)return {};
 if(due.any())ready&=due;
 if(ready.none())return {};
 Quotes edges,slot;edges.fill(p,false);slot.fill(p,true);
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
    list.push_back({raw+edges.remain[y]+slot.remain[y]+.5*slots.leaving[y][t],raw,spent,y});
 }
 if(list.empty())return {};
 sort(list.begin(),list.end(),[](auto a,auto b){return a.key>b.key;});
 queued+=list.size();branch->p=move(p);return branch;
}
void search(double until){
 auto q=expand(Prefix{});
 while((q||!heap.empty())&&sec()<until&&queued<=55000&&heap.size()<=20000){
   if(!q){q=heap.top();heap.pop();}
   Prefix p=q->p;Move a=q->list.back();q->list.pop_back();--queued;
   if(!q->list.empty())heap.push(q);
   int y=a.y;p.raw=a.raw;p.spent=a.spent;p.path.push_back(y);p.set.set(y);
   p.ds+=model.D[y];p.zs+=model.E[y]-ScaleF*job[y].fee;p.flow+=model.E[y];
   if(int(p.path.size())==n){
      auto s=eval(p.path);assert(s.bill<=capB&&ScaleF*s.bill==p.spent+model.minBill);
      ++leaves;judge(p.path);q.reset();
   }else q=expand(move(p));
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
 double h=Q;
 for(int i=0;i<n;++i){
   int mx=0;for(int j=0;j<n;++j)mx=max(mx,arc[i][j].gain);
   h+=.92*mx;
 }
 m.learn(max(1.,h),double(m.minBill)/(ScaleF*capB)>.988?14.:1.,0);
 slots.init(m,10);
 search(until);
 cerr<<setprecision(13)<<"nodes "<<nodes<<" leaves "<<leaves<<" queued "<<queued<<" defects "<<holes<<" augment "<<repaired<<" score "<<best<<" sec "<<sec()<<"\n";
 for(int x:answer)cout<<x+1<<" ";cout<<"\n";return answer.empty()?3:0;
}
