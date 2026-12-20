#include "solve.hpp"
using namespace routing;using namespace routing::recover;
double score(Sol z){return z.bill<=capB?100.*(Q+z.arcs.gain)/max(1,Q+100000*(n-1))*exp(-z.bill*invB-z.arcs.risk/5e5):0;}
struct Search {
 Dual d;
 double end=0,ub=100,best=-1,start=0;
 int nodes=0,leaves=0,depth=0,runs=0;
 Seq p,champ;
 void visit(Node &u,int t,int fanout){
    if(t==n){
       auto val=eval(p);assert(val.bill<=capB&&val.bill*unit==u.s.bound);
       leaves++;
       if(score(val)>best){best=score(val);champ=p;if(leaves==1)start=best;}
       return;
    }
    if(sec()>end||fanout<=0)return;
    nodes++;depth=max(depth,t);
    auto moves=u.scan(d,t);
    if(moves.empty())return;
    // A child owns its own two residual permutations and inherited prices.
    int tried=0,prev=leaves;
    for(auto z:moves){
       if(sec()>end||leaves-prev>=fanout)return;
       auto v=make_unique<Node>(u);v->extend(d,t,z);p[t]=z.i;
       if(tried++==0)visit(*v,t+1,max(1,fanout-(t*2>n?2:1)));
       else visit(*v,t+1,1);
       if(tried>=3&&leaves>prev)return;
    }
 }
 void solve(double until,int k){
    end=until;d.f.init();p.resize(n);
    auto r=make_unique<Node>();
    double h=max(1.,Q+60000.*(n-1));d.build(h,1.);
    if(!r->init(d))return;
    ub=min(100.,100*h/max(1,Q+100000*(n-1))*exp((Q-h)/h-r->optimistic(d)/10000));
    visit(*r,0,k);++runs;
 }
};
int main(int argc,char**argv){
 AstraTextReader f;if(!f.load()||!f.finish())return 2;
 auto s=make_unique<Search>();
 s->solve(argc>1?atof(argv[1]):3.91,argc>2?atoi(argv[2]):1);
 for(int i:s->champ)cout<<i+1<<" ";cout<<"\n";
 cerr<<setprecision(13)<<s->nodes<<" "<<s->depth<<" "<<s->leaves<<" "<<s->start<<" "<<s->best<<" "<<s->ub<<" "<<sec()<<" "<<1.*s->d.f.root/unit/capB<<"\n";
 return s->champ.empty()?1:0;
}
