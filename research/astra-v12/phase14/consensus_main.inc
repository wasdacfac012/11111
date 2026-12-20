// V14 consensus poset. No external file is required in "cold" mode.
// Optional warm starts are only for controlled same-instance experiments.
namespace consensus {
using namespace astra_chain;
constexpr int D=1<<20;
constexpr L LIMIT=1000000000000000LL;
struct Quantity{
 L count=0, weight=0;
 int width=0;
 void add(Quantity z){
   count=min(LIMIT,count+z.count); weight=min(LIMIT,weight+z.weight);
   width=max(width,z.width);
 }
};
Seq inverse(const Seq& p){Seq x(n);for(int i=0;i<n;++i)x[p[i]]=i;return x;}
// Count all decreasing subsequences and their first length moment.
// One additional state counts the root; a non-empty antichain of size
// d represents exactly d incoming edges of its generated ideal.
Quantity countWork(const Seq&p,const Seq&q){
 Seq b=inverse(q);Quantity all{1,1,0};
 vector<Quantity> tree(n+1);
 for(int v:p){
   int z=n-b[v];Quantity cur{1,0,0};
   for(int h=z-1;h>0;h-=h&-h)cur.add(tree[h]);
   cur.weight=min(LIMIT,cur.weight+cur.count);++cur.width;
   for(int h=z;h<=n;h+=h&-h)tree[h].add(cur);
   all.add(cur);
 }
 return all;
}
Seq interpolate(const Seq&p,const Seq&q,int t){
 Seq a=inverse(p),b=inverse(q),r=p;
 auto key=[&](int u){return (D-t)*a[u]+t*b[u];};
 stable_sort(r.begin(),r.end(),[&](int u,int v){return key(u)<key(v);});return r;
}
pair<int,Seq> gate(const Seq&p,const Seq&q){
 auto fits=[](Quantity z){return z.count<=112000&&z.weight<=430000&&z.width<=KMAX;};
 if(fits(countWork(p,q)))return {D,q};
 int lo=0,hi=D;
 while(lo+1<hi){int t=(lo+hi)/2;
    if(fits(countWork(p,interpolate(p,q,t))))lo=t;else hi=t;
 }
 return {lo,interpolate(p,q,lo)};
}
// The arc and position assignments need not be legal permutations under
// precedence. Only their suggested order is used. Every original constraint
// survives in the augmented DAG, even when the assignment violates it.
Seq guide(const Seq&p,const string&method){
 if(n<2||Q+bestSol.arcs.gain<=0)return p;
 int alpha=0;for(int i=0;i<n;++i)if(!job[i].tok)alpha=1;
 c.build(alpha,0,(capB-bestSol.bill)*40<capB?3*M:M,Q+bestSol.arcs.gain,24);
 graph.build();
 Check base;base.verify({},-inf,false);
 opt.build(10,base.arcs);
 double deadline=sec()+max(0.,(stopAt-sec())*.35);
 for(double tau:{.024,.005,.001,.0002})if(sec()<deadline)opt.lbfgs(35,tau,deadline);
 Check fit;fit.verify(opt.x,-inf,false);
 const auto& slot=fit.slot;
 if(method=="slot")return slot.owner.size()==size_t(n+1)?Seq(slot.owner.begin(),slot.owner.begin()+n):p;
 const auto& ar=fit.arcs;Seq pos=inverse(p);
 vector<L> point(n),cnt(n,1);
 for(int i=0;i<n;++i)point[i]=slot.mate[i];
 auto rc=[&](int i,int t){return slot.w[i][t]==-inf?inf:-slot.w[i][t]-slot.u[i]-slot.v[t];};
 for(int i=0;i<n;++i){
    int j=ar.mate[i];if(j==n)continue;
    pair<L,int> optPair{inf,INT_MAX};int r=-1;
    for(int t=max(Lo[i],Lo[j]-1);t<=min(Hi[i],Hi[j]-1);++t){
      if(rc(i,t)==inf||rc(j,t+1)==inf)continue;
      pair<L,int> z{rc(i,t)+rc(j,t+1),abs(t-pos[i])+abs(t+1-pos[j])};
      if(z<optPair){optPair=z;r=t;}
    }
    if(r>=0){point[i]+=r;point[j]+=r+1;cnt[i]++;cnt[j]++;}
 }
 Seq out=p;stable_sort(out.begin(),out.end(),[&](int i,int j){return point[i]*cnt[j]<point[j]*cnt[i];});
 return out;
}
void impose(const Seq&p,const Seq&q){
 Seq b=inverse(q);
 // p is topological, so all new edges and the old closure have a common order.
 for(int t=0;t<n;++t){
    int u=p[t];
    for(int s=0;s<t;++s)if(b[p[s]]<b[u])preds[u].set(p[s]);
    for(int s=0;s<t;++s)if(preds[u][p[s]])preds[u]|=preds[p[s]];
    Lo[u]=max(Lo[u],int(preds[u].count()));
 }
 for(int u=0;u<n;++u)succs[u].reset();
 for(int u=0;u<n;++u)for(int j=0;j<n;++j)if(preds[u][j])succs[j].set(u);
 for(int u=0;u<n;++u)Hi[u]=min(Hi[u],n-1-int(succs[u].count()));
 if(eval(p).bill>capB)throw logic_error("incumbent lost");
}
Seq readParent(const char*arg){
 ifstream f(arg);Seq p(n);for(int&i:p){if(!(f>>i)||i<=0||i>n)throw invalid_argument("parent");--i;}
 string excess;if(f>>excess||eval(p).bill>capB)throw logic_error("bad parent");
 return p;
}
int run(int argc,char**argv){
 if(argc<3)return 2;stopAt=stod(argv[1]);string method=argv[2];mode=1;
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(n==1&&!Q)Q=1;
 Seq p,q;
 if(method=="cold"){warm();if(!have)return 3;p=best;}
 else if(argc>=4){p=readParent(argv[3]);offer(p);}else return 2;
 if(method=="pair"&&argc==5){
   q=readParent(argv[4]);offer(q);if(best==q)swap(p,q);
 }else if(method=="joint"||method=="slot"||method=="cold"){
   try{q=guide(p,method);}catch(const exception&ex){cerr<<"proposal failed: "<<ex.what()<<"\n";return 4;}
 }else return 2;
 auto raw=countWork(p,q);auto [t,b]=gate(p,q);auto pred=countWork(p,b);
 double initial=pts(bestLo);L before=bestSol.bill;
 double prep=sec();impose(p,b);cover();
 bool built=!unsupported&&sec()<stopAt&&resourceGraph.build(stopAt);
 if(built){
    if(!resourceGraph.feasible||resourceGraph.size()>size_t(pred.count)||
       resourceGraph.totalStates>size_t(pred.weight)||k>pred.width)throw logic_error("projection size");
    resourceGraph.train(min(stopAt,sec()+.48*(stopAt-sec())));
    if(sec()<stopAt)resourceGraph.search();else interrupted=true;
 }
 bool exact=built&&!interrupted&&otherHi<=bestLo;
 if(eval(best).bill>capB)throw logic_error("illegal");
 for(int i:best)cout<<i+1<<" ";cout<<"\n";
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(16)<<"{\"method\":\""<<method<<"\",\"raw_ideals\":"<<raw.count<<",\"raw_states\":"<<raw.weight
 <<",\"raw_width\":"<<raw.width<<",\"t\":"<<t<<",\"max_ideals\":"<<pred.count<<",\"max_states\":"<<pred.weight
 <<",\"width\":"<<k<<",\"built\":"<<built<<",\"ideals\":"<<resourceGraph.size()<<",\"states\":"<<resourceGraph.totalStates
 <<",\"expanded\":"<<expandedLabels<<",\"before\":"<<initial<<",\"start_bill\":"<<before<<",\"score\":"<<pts(bestLo)
 <<",\"restricted_exact\":"<<exact<<",\"prep\":"<<prep<<",\"rss_kib\":"<<ru.ru_maxrss<<",\"time\":"<<sec()<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return consensus::run(argc,argv);}catch(const exception&e){cerr<<e.what()<<'\n';return 4;}}
