// Exact bounded-time proof search on broad windows (2..56 tasks).
// Warm construction is generated from the same input. No external route.
#define main warm_experiment_main
#include "certconstruct.cpp"
#undef main
#ifdef CERTCUT
#include "certcut.hpp"
struct TaxMethod:certmatch::Coupling {
 certmatch::L query(const certmatch::Table::State &s,int row,int col)const{return combine(s,row,col);}
};
#else
#include "certtax.hpp"
using TaxMethod=certmatch::Both;
#endif
namespace proving{
using Wide=__int128_t;
constexpr int bits=18;
int compare(int X,int Y,Wide d){
 Wide K=Wide(capB)*500000;
 if(X==Y)return X==0?0:(d<0)-(d>0);
 int sg=1;if(X<Y)swap(X,Y),sg=-1,d=-d;
 if(d<=0||Y==0)return sg;
 L u=X-Y,v=X+Y;
 if(Wide(2)*K*u>=d*v)return sg;
 if(Wide(2)*K*u*v<=d*(Wide(v)*v-Wide(u)*u))return -sg;
 if(5*u>=4*v)return sg;
 constexpr Wide S=Wide(1)<<56;
 Wide z=S*u/v,h=z+1,ll=z*z/S,hh=h*h/S+1;
 Wide bot=0,top=0;
 for(int k=1;k<256;k+=2){
    bot+=2*z/k;top+=2*h/k+1;
    if(bot*K>d*S)return sg;
    z=z*ll/S;h=h*hh/S+1;
    if((top+6*h/(k+2)+1)*K<d*S)return -sg;
 }
 throw runtime_error("unresolved");
}
struct Record{
 L c;int gain,risk;
 Wide penalty()const{return Wide(c)*500000+Wide(capB)*risk;}
 bool dominates(const Record&b,int left)const{
    if(c>b.c)return false;
    Wide delta=penalty()-b.penalty(),k=Wide(500000)*capB;
    if(gain>=b.gain){
       if(delta<=0)return true;
       return k*(gain-b.gain)>=delta*(Q+gain+100000LL*left);
    }
    return (-delta)*(Q+gain)>=k*(b.gain-gain);
 }
};
struct Memory{uint64_t key=0;int count=0;Record value[3];};
struct DFS{
 Certificate d;
 TaxMethod tx,ty;
 L bound=certmatch::inf;
 int H=0,mode=1;
 Seq ans,seq;Record best{};
 vector<Memory> memo;
 L entered=0,cuts=0,drops=0,extra=0,cross=0,terminal=0,improve=0;
 double end=3.9;
 L ceildiv(Wide a,L b){return L(a/b+(a%b>0));}
 void record(const Seq&p){
    auto sol=eval(p);if(sol.bill>capB)return;
    Record cand{sol.bill,sol.arcs.gain,sol.arcs.risk};
    int X=Q+cand.gain;
    if(!ans.empty()&&compare(X,Q+best.gain,cand.penalty()-best.penalty())<=0)return;
    ++improve;best=cand;ans=p;
    if(!X)return;
    L x=ceildiv(Wide(2)*scale*cand.c,capB)+cand.risk*(2*scale/500000);
    x+=ceildiv(Wide(2)*scale*(Q-H),H)+ceildiv(Wide(2)*scale*(H-X),X);
    bound=min(bound,x);
 }
 bool memoized(const Prefix&p,int left,Link a){
    uint64_t key=(p.rent.seen.to_ullong()<<6)+p.last+1;
    auto &m=memo[(key*0x9e3779b985ebca87ULL)>>(64-bits)];
    Record r{p.rent.used,a.gain,a.risk};
    if(m.key!=key){m.key=key;m.count=0;}
    for(int i=0;i<m.count;i++)if(m.value[i].dominates(r,left)){
       if(m.value[i].gain<a.gain||m.value[i].penalty()>r.penalty())++cross;
       return true;
    }
    int count=0;
    for(int i=0;i<m.count;i++)if(!r.dominates(m.value[i],left))m.value[count++]=m.value[i];
    count=min(count,2);m.value[count]=r;m.count=count+1;
    return false;
 }
 void visit(Prefix&p,int t,Link a){
    if((++entered&255)==0&&sec()>end)throw runtime_error("time");
    if(t==n){++terminal;record(seq);return;}
    if(t&&memoized(p,n-t,a)){++drops;return;}
    Choice local[56];int len=0;
    int due[56]{},last=n-1;
    for(int i:p.rent.rem)++due[Hi[i]];
    for(int h=t,num=t;h<n;h++)if((num+=due[h])>h){last=h;break;}
    for(int j:p.rent.rem){
       if(Hi[j]>last||Lo[j]>t||(preds[j]&~p.rent.seen).any())continue;
       if(d.edge.cost[p.last][j]>=certmatch::inf||d.slot.cost[t][j]>=certmatch::inf)continue;
       I low=max(d.f.slot[t][j],d.f.edge[p.last][j]);
       if(low>capB*unit-p.rent.bound)continue;
       L value=p.after(d,t,j,low);
       L bonus=p.edge.extra+p.slot.extra+d.edge.adjustment(p.edge,p.last,j)+d.slot.adjustment(p.slot,t,j);
       if(!mode)value-=bonus;
       if(value>=bound){++cuts;if(mode&&value-bonus<bound)++extra;continue;}
       I step=p.rent.delta(d.f,j);
       if(step>capB*unit-p.rent.bound)continue;
       value+=2*(d.bill(p.rent.bound+step)-d.bill(p.rent.bound+low));
       if(value>=bound){++cuts;if(mode&&value-bonus<bound)++extra;continue;}
       if(mode==2){
         L inc=tx.query(p.edge,p.last,j)+ty.query(p.slot,t,j);
         if(value+inc>=bound){++cuts;++extra;continue;}
         value+=inc;
       }
       local[len++]={value,0,j,step};
    }
    sort(local,local+len);
    for(int k=0;k<len;k++){
       auto q=local[k];if(q.key>=bound){cuts+=len-k;break;}
       Prefix child=p;child.extend(d,t,q.j,q.delta);seq[t]=q.j;
       visit(child,t+1,a+arc[p.last][q.j]);
    }
 }
};
}
int main(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish()||n>56||n<2)return 2;
 auto q=make_unique<proving::DFS>();q->mode=argc>1?(atoi(argv[1])?2:1):2;
 if(argc>2)q->end=clamp(atof(argv[2]),.03,4.0);
 auto warm=make_unique<Model>();warm->width=8;warm->kth=6;
 warm->record(topo);if(warm->d.make(Q+60000LL*(n-1),14))warm->search();
 auto z=eval(warm->ans);int h=z.bill<=capB?Q+z.arcs.gain:0;
 q->H=h>=10000?h:Q+60000*(n-1);
 if(!warm->ans.empty())q->record(warm->ans);
 warm.reset();
 string status="complete";q->seq.resize(n);q->memo.resize(1<<proving::bits);
 try{
    if(q->d.make(q->H,14)){if(q->mode==2){q->tx.build(q->d.edge);q->ty.build(q->d.slot);}Prefix p;p.begin(q->d);q->visit(p,0,Link{});}
 }catch(const runtime_error&e){status=e.what();}
 cerr<<"status="<<status<<" h="<<h<<" nodes="<<q->entered<<" cut="<<q->cuts<<" extra="<<q->extra
 <<" memo="<<q->drops<<" crossed="<<q->cross<<" leaves="<<q->terminal<<" records="<<q->improve<<" sec="<<sec()<<"\n";
 if(q->ans.empty())return 3;
 for(int i:q->ans)cout<<i+1<<' ';cout<<'\n';
}
