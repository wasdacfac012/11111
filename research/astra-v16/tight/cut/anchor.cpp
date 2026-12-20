// Isolated development test on a supplied first-stage route.
// Joint matching over all broken donor arcs, including nonmetric negative costs.
#include "model.hpp"
#include "transport.hpp"
#include "restrict.hpp"
using Key=uint64_t;
struct Relink {
 Live f;
 void prep(int x){f.prepare(road,x);}
 int quote(int x,int b)const{return b==x?0:f.delta(road,b,x);}
 void extend(const Relink&old,int x,int b){
   if(x==b){f.k=old.f.k;f.total=old.f.total;int h=f.k;
      copy_n(old.f.u,h,f.u);copy_n(old.f.v,h,f.v);
      copy_n(old.f.s,h,f.s);copy_n(old.f.d,h,f.d);
   }else f.extend(old.f,road,b,x);
 }
};
struct State{
 Bits used,active;
 Key key;
 int tail;
 L bill,chosen;
};
struct Move{
 double val;Key id;
 L bill,chosen;
 short parent,y;
 bool operator<(const Move&m)const{return val<m.val;}
};
struct Prev{int h,x;};
Seq bestOrder;
Sol bestSol;
double best=-1;
int mat[Max][Max];
Key a[Max],b[Max];
long long visits=0;
void consider(const Seq&p){
 auto s=eval(p);
 if(s.bill>capB)return;
 double v=100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-double(s.bill)/capB-s.arcs.risk/500000.);
 if(v>best)best=v,bestOrder=p,bestSol=s;
}
int follow[Max],low[Max],high[Max];
Load loads[Max];Bits pred[Max],late[Max],feasible[Max];
#ifdef PACK
#include "fragments.hpp"
#endif
void run(bool rev,int width,int type,double mu,double stop){
 L anchorBill=bestSol.bill;Seq seq=bestOrder;
 if(rev)reverse(seq.begin(),seq.end());
 int H=max(1,Q+bestSol.arcs.gain);
 double c=double(H)/capB;
 for(int t=0;t<=n;++t){
    int x=t?seq[t-1]:n,y=t==n?n:seq[t];
    road.root[y]=x;follow[x]=y;
 }
 for(int i=0;i<n;i++){
    pred[i]=rev?succs[i]:preds[i];
    low[i]=rev?n-1-Hi[i]:Lo[i];high[i]=rev?n-1-Lo[i]:Hi[i];
    loads[i]=job[i];if(rev)swap(loads[i].tok,loads[i].fee);
 }
 for(int t=0;t<n;t++){
    late[t].reset();feasible[t].reset();
    for(int i=0;i<n;i++){
       if(high[i]<=t)late[t].set(i);
       if(low[i]<=t&&t<=high[i])feasible[t].set(i);
    }
 }
 for(int i=0;i<=n;i++){
    int w[Max];
    for(int j=0;j<=n;j++){
       Link e=rev?arc[j][i]:arc[i][j];
       w[j]=int(llround(e.risk*(H/500000.)))-e.gain;
       if(i==j||(i<n&&j<n&&(pred[i][j]||low[i]+1>high[j])))w[j]=200000;
    }
    for(int z=0;z<=n;z++)road.orig[i][z]=mat[i][z]=w[follow[z]]-w[follow[i]];
 }
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)road.d[i][j]=mat[i][j];
 if(type==1){
    for(int k=0;k<=n;k++)for(int i=0;i<=n;i++){
       int delta=mat[i][k];
       for(int j=0;j<=n;j++)road.d[i][j]=min(road.d[i][j],delta+mat[k][j]);
    }
 }else if(type==2){
    for(int i=0;i<=n;++i){
       int m1=1000000;
       for(int j=0;j<=n;++j)if(j!=i)m1=min(m1,mat[i][j]);
       for(int j=0;j<=n;++j)road.d[i][j]=min(road.d[i][j],max(0,m1));
    }
 }
 for(int i=0;i<=n;i++)road.d[i][i]=0;
 #ifdef PACK
 fragment::setup(seq);
#endif
 State initial{};initial.tail=n;initial.bill=bestSol.bill;
 for(int i=0;i<n;i++)if(pred[i].none())initial.active.set(i);
 vector<State> cur{initial},next;
 vector<Relink> r0(width),r1(width);
 vector<Prev> trace(1);trace.reserve(n*width+1);
 vector<Move> opt;Key keys[8192];int tags[8192]{};
 int first=0,kmax=0;
 for(int t=0;t<n;t++){
    if(sec()>=stop)return;
    opt.clear();
    for(int h=0;h<int(cur.size());h++){
       auto&s=cur[h];
       auto&r=r0[h];int x=s.tail;
       Bits candidates=s.active&feasible[t],forced=late[t]&~s.used;
       if(forced.any()){
          if(forced.count()>1)continue;
          candidates&=forced;
       }
       if(candidates.none())continue;
       r.prep(x);kmax=max(kmax,r.f.k);
       Load prefix{};
       int old=opt.size();
       for(int y:seq)if(!s.used[y]){
          if(candidates[y]){
             int z=road.root[y];
             L bill=s.bill+loads[y].tok*prefix.fee-loads[y].fee*prefix.tok;
             L chosen=s.chosen+mat[x][z];
             double key=chosen+r.f.total+r.quote(x,z)+c*(bill-anchorBill)*mu;
             opt.push_back({key,s.key+a[y]+b[y],bill,chosen,short(h),short(y)});
          }
          prefix=prefix+loads[y];
       }
       visits+=int(opt.size())-old;
       if(int(opt.size())>old+12){
          nth_element(opt.begin()+old,opt.begin()+old+12,opt.end());opt.resize(old+12);
       }
#ifdef PACK
       fragment::collect(s);
       for(int j=old;j<int(opt.size());++j){
          auto&move=opt[j];
          double f=fragment::solve(move,t,first+h,trace,rev,c*mu,anchorBill,type==0);
          if(type==0)move.val=f;
       }
#endif
    }
    if(opt.empty())return;
    next.clear();
    int keep=min<int>(2*width+5,opt.size());
    if(keep<int(opt.size()))nth_element(opt.begin(),opt.begin()+keep,opt.end());
    sort(opt.begin(),opt.begin()+keep);
    for(int j=0;j<keep&&int(next.size())<width;++j){
       auto&m=opt[j];int slot=int(m.id*135234547119uLL>>51);
       while(tags[slot]==t+1&&keys[slot]!=m.id)slot=(slot+1)&8191;
       if(tags[slot]==t+1)continue;
       tags[slot]=t+1;keys[slot]=m.id;
       int h=m.parent,y=m.y;
       State z=cur[h];
       r1[next.size()].extend(r0[h],z.tail,road.root[y]);
       z.used.set(y);z.active.reset(y);z.key+=a[y];z.tail=y;z.bill=m.bill;z.chosen=m.chosen;
       for(int j:rev?pre[y]:post[y])if((pred[j]&~z.used).none())z.active.set(j);
       next.push_back(z);trace.push_back({first+h,y});
    }
    first=trace.size()-next.size();cur.swap(next);r0.swap(r1);
 }
 for(int h=0;h<int(cur.size());h++){
    int i=first+h;Seq p(n);
    for(int z=n-1;z>=0;z--){p[rev?n-1-z:z]=trace[i].x;i=trace[i].h;}
    if(eval(p).bill!=cur[h].bill)throw logic_error("donor ledger");
    consider(p);
 }
 cerr<<"pass "<<rev<<" "<<type<<" "<<kmax<<" "<<visits<<" "<<best<<" "<<sec()<<"\n";
}
#ifndef UNIT_TEST
int main(int argc,char**argv){
  AstraTextReader rd;if(!rd.load()||!rd.finish()||argc<2)return 2;
  Seq p(n);ifstream f(argv[1]);for(int&i:p){if(!(f>>i))return 2;--i;}
  consider(p);if(best<0)return 2;
  int w=argc>2?stoi(argv[2]):140;if(w>1500||w<1)return 2;
  double end=argc>3?stod(argv[3]):2.;
  mt19937_64 rand(679148);
  for(int i=0;i<=n;++i)a[i]=rand(),b[i]=rand();
  L smith=fixedBill;
  for(int i=0;i<n;++i)for(int j=0;j<i;++j)smith+=min(job[i].tok*job[j].fee,job[j].tok*job[i].fee);
  double initial=best,mu=smith>.988*capB?14.:1.;
  cerr<<setprecision(13)<<"start "<<best<<"\n";
  for(int type=0;type<3;++type)for(int r=0;r<=1;++r)if(sec()<end)run(r,w,type,mu,end);
  cerr<<"gain "<<best-initial<<" best "<<best<<" sec "<<sec()<<"\n";
  for(int x:bestOrder)cout<<x+1<<" ";cout<<'\n';
}
#endif
