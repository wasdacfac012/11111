// Standalone prototype using isotonic projection, assignment and an actual-prefix
// dynamic program. No input other than the instance and solver options.
#include "model.hpp"
#include "positions.hpp"
#ifdef LIVE
#include "restrict.hpp"
#endif
Model model;
using Key=uint64_t;
constexpr int limitW=900;
Key salt[Max],salt2[Max];
Bits active[Max],expires[Max],targets[Max],possible[Max];
double best=0;
Seq bestPath;
Sol bestEval;
long long trials=0,evaluated=0;
L least=INF;
double value(Sol s){
 return (s.bill>capB||Q+s.arcs.gain<=0)?0:
      100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-double(s.bill)/capB-s.arcs.risk/500000.);
}
void consider(const Seq&p){
 Sol s=eval(p);if(s.bill==INF)return;least=min(least,s.bill);
 double score=value(s);
 if(s.bill<=capB&&(bestPath.empty()||best<score))best=score,bestPath=p,bestEval=s;
}
struct State{
 Bits used,available;
 Key key;
 L D,Z,F,paid;
 int tail;
 double raw,potential;array<short,Max> slack;
};
struct Move{
 double total,raw,potential;Key key;int from,to;
 bool operator<(const Move&e)const{return total<e.total;}
};
struct Trace{int parent,node;};
L off[Max][Max];
Bits before[Max],after[Max];
vector<int> open[Max];
double edge[Max][Max],follow[Max][Max];
void prepare(bool rev){
 auto&m=model;
 for(int i=0;i<n;++i)before[i]=rev?succs[i]:preds[i],after[i]=rev?preds[i]:succs[i];
 for(int t=0;t<n;++t){
    active[t].reset();expires[t].reset();
    for(int i=0;i<n;++i){
       int lo=rev?n-1-Hi[i]:Lo[i],hi=rev?n-1-Lo[i]:Hi[i];
       if(lo<=t&&t<=hi)active[t].set(i);
       if(hi<=t)expires[t].set(i);
       off[i][t]=rev?m.inv[t][i]:m.inv[i][t];
    }
 }
 for(int i=0;i<n;++i){targets[i].reset();for(int j=i+1;j<n;++j)if(expires[j]!=expires[i]){targets[i].set(j);break;}}
 for(int i=0;i<=n;++i){
    possible[i].reset();open[i].clear();
    for(int j=0;j<n;++j){
       int x=rev?j:i,y=rev?i:j;
       if(m.floorQ[x][y]==INF)continue;
       possible[i].set(j);
       edge[i][j]=arc[x][y].risk*(m.H/500000.)-arc[x][y].gain-m.u[x]-m.v[y]-slots.a[x]-slots.b[y];
       open[i].push_back(j);
       if(i<n)follow[i][j]=edge[i][j]+(rev?-1.:1.)*m.alpha*(m.D[i]*m.Y[j]+(m.E[i]-ScaleF*job[i].fee)*m.D[j]);
    }
 }
}
double endTime;bool second=true;
double wave(bool rev,int width,double stop,int maxChoice,bool light=false){
 auto&m=model;
 prepare(rev);slots.orient(rev);
#ifdef LIVE
 if(!light){
    contactCalendar.build(road,rev,false);
    positionCalendar.build(timetable,rev,true);
 }
 struct Ship{Live a,p;};
#else
 struct Guard{bool rev;Guard(bool b):rev(b){if(rev)road.flip();}~Guard(){if(rev)road.flip();}}guard(rev);
 struct Ship{Shipment a,p;};
#endif
 vector<Ship> ship(width),expand(width);
 int highA=0,highP=0;long long sums=0,sumA=0,sumP=0;
 struct Log{int &x,&y;long long &a,&b,&z;
 ~Log(){cerr<<"defects "<<x<<" "<<y<<" "<<a/double(max(1LL,z))<<" "<<b/double(max(1LL,z))<<"\n";}
 } log{highA,highP,sumA,sumP,sums};
 State empty{};empty.tail=n;
 for(int i=0;i<n;++i)empty.slack[i]=i+1-int(expires[i].count());
 for(int i=0;i<n;++i)if(before[i].none())empty.available.set(i);
 vector<State>cur{empty},next;
 vector<Move>all;
 vector<Trace>traces;traces.reserve(n*width+1);traces.push_back({-1,n});int old=0;
 const double a=m.alpha;
 Key keymap[16384]{};int stamp[16384]{};
 L slack=ScaleF*capB-m.minBill;
 for(int t=0;t<n;++t){
    if(sec()>=stop)return -1;
    all.clear();
#ifdef LIVE
    bool diffA=!light&&contactCalendar.update(road,t,cur);
    bool diffP=!light&&positionCalendar.update(timetable,t,cur);
#endif
    for(int h=0;h<int(cur.size());++h){
       auto&s=cur[h];int i=s.tail;
       Bits due=expires[t]&~s.used;
       Bits avail=possible[i]&active[t]&s.available;
       if(due.any()){
          if(due.count()>1)continue;
          avail&=due;
       }
       L d=rev?m.totalD-s.D:s.D,z=rev?-m.totalY-s.Z:s.Z;
       L common=d*m.Y[i]+z*m.D[i];
       double start=s.raw+a*common;
       int left=all.size();
       int loc=rev?n-1-t:t;
       double future=s.potential;
       for(auto [w,c]:slots.delta[t])if(!s.used[w])future+=c;
       int r=t;while(r+1<n&&s.slack[r]>0)++r;
       avail&=expires[r];if(avail.none())continue;
       int sink=rev?road.root[i]:i;
       auto&f=ship[h];
       highA=max(highA,f.a.k);highP=max(highP,f.p.k);
       ++sums;sumA+=f.a.k;sumP+=f.p.k;
#ifdef LIVE
       if(diffA)f.a.repair(road);
       if(diffP)f.p.repair(timetable);
#endif
       if(!light){f.a.prepare(road,sink);f.p.prepare(timetable,timetable.root[loc]);}
       int loc2=rev?loc-1:loc+1;
       double adjusted[Max],tau[Max];
       Bits known;
       auto offer=[&](int v){
          int dx=light?0:f.a.delta(road,rev?v:road.root[v],sink);
          int dy=light?0:f.p.delta(timetable,v,timetable.root[loc]);
          double val=a*(d*m.Y[v]+z*m.D[v])-slots.phi[v];
          adjusted[v]=val+dx+dy;
          if(t+1<n)tau[v]=adjusted[v]+.5*(rev?slots.entering[v][loc2]:slots.leaving[v][loc2]);
          known.set(v);
          return make_pair(dx,dy);
       };
       for(int j=avail._Find_first();j<n;j=avail._Find_next(j)){
          L add=d*m.Y[j]+z*m.D[j];
          double raw=start+edge[i][j]+a*add-slots.phi[j]-slots.clock[loc];
          double p=future;
          if(t+1<n&&slots.lag[t+1][j]<1e23)p-=slots.lag[t+1][j];
          else p-=slots.lag[t][j];
          double bound=.5*(rev?slots.entering[j][loc]:slots.leaving[j][loc]);
          if(bound>1e22)continue;
          auto [dx,dy]=offer(j);
          double key=raw+bound+f.a.total+dx+max(p,double(f.p.total+dy));
          all.push_back({key,raw,p,s.key+salt[j]+salt2[j],h,j});
       }
       trials+=int(all.size())-left;
       if(int(all.size())-left>maxChoice){
          nth_element(all.begin()+left,all.begin()+left+maxChoice,all.end());
          all.resize(left+maxChoice);
       }
       if(second&&!light&&t+1<n){
          int posPi=f.p.delta(timetable,timetable.root[loc2],timetable.root[loc]);
          for(int c=left;c<int(all.size());c++){
             auto&opt=all[c];int j=opt.to;
             Bits ext=s.available;
             for(int w:rev?pre[j]:post[j])if((before[w]&~s.used).count()==1)ext.set(w);
             ext&=active[t+1];ext&=possible[j];
             double e=1.e30;
             for(int w=ext._Find_first();w<n;w=ext._Find_next(w)){
                if(!known[w])offer(w);
                e=min(e,tau[w]+follow[j][w]);
             }
             L dj=d+(rev?-m.D[j]:m.D[j]),zj=z+(rev?-1:1)*(m.E[j]-ScaleF*job[j].fee);
             int arcPi=f.a.delta(road,rev?road.root[j]:j,sink);
             double fixed=start+edge[i][j]-slots.clock[loc]+adjusted[j]+f.a.total+f.p.total
                      +a*(dj*m.Y[j]+zj*m.D[j])-posPi-arcPi-slots.clock[loc2];
             opt.total=max(opt.total,fixed+e);
          }
       }
    }
    if(all.empty())return 0;
    int used=0;
    next.clear();
    while(int(next.size())<width&&used<int(all.size())){
       int keep=min<int>(all.size(),used+2*width+10);
       if(keep<int(all.size()))nth_element(all.begin()+used,all.begin()+keep,all.end());
       sort(all.begin()+used,all.begin()+keep);
       for(int a=used;a<keep&&int(next.size())<width;++a){
          auto opt=all[a];Key k=opt.key;
          int ptr=int(k*1192345293892842121ull>>50);
          while(stamp[ptr]==t+1&&keymap[ptr]!=k)ptr=(ptr+1)&16383;
          if(stamp[ptr]==t+1)continue;
          int y=opt.to;
          auto&s=cur[opt.from];
          State p=s;p.tail=y;p.used.set(y);p.key+=salt[y];p.raw=opt.raw;p.potential=opt.potential;
          p.D+=m.D[y];p.Z+=m.E[y]-ScaleF*job[y].fee;
          p.F+=rev?-m.E[y]:m.E[y];
          p.paid+=m.D[y]*((rev?s.F:p.F)-m.mandatory[y]);
          Bits un=~p.used;
          for(int w=un._Find_first();w<n;w=un._Find_next(w))p.paid+=off[y][w];
          ++evaluated;
          if(p.paid>slack)continue;
          stamp[ptr]=t+1; keymap[ptr]=k;
          int deadline=rev?n-1-Lo[y]:Hi[y];
          for(int t1=t+1;t1<deadline;++t1)--p.slack[t1];
          p.available.reset(y);
          for(int w:rev?pre[y]:post[y])if((before[w]&~p.used).none())p.available.set(w);
          int i=s.tail,loc=rev?n-1-t:t;
          auto&z=expand[next.size()];auto&prev=ship[opt.from];
          if(!light){
             z.a.extend(prev.a,road,rev?y:road.root[y],rev?road.root[i]:i);
             z.p.extend(prev.p,timetable,y,timetable.root[loc]);
          }
          traces.push_back({old+opt.from,y});next.push_back(p);
       }
       used=keep;
    }
    if(next.empty())return 0;
    old=traces.size()-next.size();cur.swap(next);ship.swap(expand);
 }
 double peak=0;
 for(int h=0;h<int(cur.size());++h){
    auto&s=cur[h];int p=old+h;
    Seq path(n);
    for(int k=n-1;k>=0;--k){
        path[rev?n-1-k:k]=traces[p].node;p=traces[p].parent;
    }
    Sol v=eval(path);
    assert(v.bill<=capB&&ScaleF*v.bill==m.minBill+s.paid);
    peak=max(peak,value(v));
    if(bestPath.empty()||value(v)>best)consider(path);
 }
 return peak;
}
void quick(bool density){
 auto&m=model;
 Bits used;
 Seq ans;
 for(int t=0;t<n;++t){
   int y=-1,deadline=n-1;
   int at[Max]{};
   for(int j=0;j<n;j++)if(!used[j])++at[Hi[j]];
   int gap=0;
   for(int h=t;h<n;h++)if((gap+=1-at[h])<=0){deadline=h;break;}
   // Earliest-deadline ties use the fitted density.
   for(int j=0;j<n;++j)if(!used[j]&&Lo[j]<=t&&t<=Hi[j]&&(preds[j]&~used).none()){
      if(Hi[j]>deadline)continue;
      if(y<0||(!density&&Hi[j]<Hi[y])||((density||Hi[j]==Hi[y])&&m.Y[j]*m.D[y]>m.Y[y]*m.D[j]))y=j;
   }
   if(y<0)return;used.set(y);ans.push_back(y);
 }
 consider(ans);
}
int main(int argc,char**argv){
 try{
   AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
   endTime=argc>1?stod(argv[1]):4.04;
   int width=argc>2?stoi(argv[2]):110;
   int opt=argc>3?stoi(argv[3]):1;
   int exactK=argc>4?stoi(argv[4]):2;
   if(width<1||width>limitW)return 2;second=argc<7||stoi(argv[6]);
#ifdef LIVE
   second=false;
#endif
   mt19937_64 rng(532894721);
   for(int i=0;i<=n;i++)salt[i]=rng(),salt2[i]=rng();
   auto&m=model;
   m.init(opt!=0);quick(false);quick(true);
#ifdef GUARDED
   hardStop=endTime;
#endif
   L available=capB*ScaleF-m.minBill;
   double tau=double(available)/(capB*ScaleF);
   double mu=tau<.012?14:1;
   double H=Q;
   for(int i=0;i<n;++i){
       int mx=0;for(int j=0;j<n;++j)mx=max(mx,arc[i][j].gain);
       H+=.92*mx;
   }
   H=min<double>(max(1.,H),max(1,Q+100000*(n-1)));
   m.learn(H,mu,opt==2?exactK:0);slots.init(m,10);
   cerr<<"setup "<<sec()<<" legal "<<m.legal<<" transfers "<<m.prices.size()<<" cuts "<<m.flows<<" fit "<<tau<<" score "<<best<<"\n";
   
#ifdef GUARDED
   const double initialScore=best;
   for(int i=0;i<2&&sec()<endTime;i++)wave(i,24,endTime,12,true);
   cerr<<"reserve "<<setprecision(13)<<best<<" "<<sec()<<"\n";
   if(tau<.012&&best==initialScore&&sec()+.5<endTime){
      mu*=1.5;m.matrix(H,mu);slots.init(m,10);
   }
#endif
   for(int it=0;it<8&&sec()<endTime;++it){
      if(it>0&&it%2==0){
          if(sec()>endTime-.45)break;
          double tangent=!bestPath.empty()?max(1,Q+bestEval.arcs.gain):H;
          if(mu>1){
             if(bestPath.empty())mu*=1.75;
             else if((capB-bestEval.bill)*ScaleF>available/8)mu=max(1.,mu*.7);
             else mu*=1.16;
          }else if(bestPath.empty())mu=2.;
          m.matrix(tangent,mu);slots.init(m,10);
      }
      int w=min(limitW,width*(1+it/2));
      double result=wave(it&1,w,endTime,16);
      cerr<<it<<" "<<w<<" "<<mu<<" "<<setprecision(12)<<result<<" "<<best<<" "<<trials<<" "<<evaluated<<" "<<sec()<<"\n";
      if(argc>5&&it+1>=stoi(argv[5]))break;
   }
   if(bestPath.empty())return 3;
   for(int i:bestPath)cout<<i+1<<" ";cout<<"\n";return 0;
 }catch(ReachedStop&){
    cerr<<"stop "<<best<<" "<<sec()<<"\n";
    if(bestPath.empty())return 3;
    for(int i:bestPath)cout<<i+1<<" ";cout<<"\n";return 0;
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
