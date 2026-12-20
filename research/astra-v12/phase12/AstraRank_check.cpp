// Exhaustive verification of the rank-synchronized dual bound and its
// prefix conditioning. Each invocation reads ONE n<=10 instance.
// g++ -O3 -std=c++17 AstraRank_check.cpp -o astra_rank_check
#include "conditional_model.hpp"
using cpp_int=__int128_t; // n<=10 ensures numerator product fits
int main(int argc,char**argv){
    using namespace astra_primal;
    AstraTextReader rd;if(!rd.load()||!rd.finish()||n<2||n>10)return 2;
    initPairCost();
    RankJointModel m;
    L mu=argc>1?atoll(argv[1]):M;int seed=argc>2?atoi(argv[2]):1;
    bool combined=argc>3&&atoi(argv[3])!=0;
    bool rebuild=argc>4&&atoi(argv[4])!=0;
    if(!(combined?m.buildCombined({},mu,.16,6,min(n,4)):m.build({},mu,.025,6,min(n,4))))return 3;
    // Random dual prices (including nonnegative precedence multipliers)
    // are independently valid, even when they worsen the root maximum.
    if(seed){
        if(opt.x.empty()){
            Match head(n+1);for(auto&e:graph.edge)head.w[e.i][e.j]=e.top;head.solve();
            m.initSmooth(6,head);
        }
        auto x=opt.x;mt19937 rng(seed);
        int off=(n+1)*m.nb;
        for(int i=0;i<n;++i) for(int b=0;b<m.nb;++b){
            x[i*m.nb+b]=(int(rng()%1000)-500)*.0004;
            x[off+i*m.nb+b]=(int(rng()%1000)-500)*.0004;
        }
        for(int r=opt.r0;r<opt.dim;++r)x[r]=(rng()%200)*.001;
        Match ar(n+1),sl(n);
        m.exactCheck(x,ar,sl,m.price,m.slope,m.shift);m.rootTop=ar.score+sl.score;
        m.arcMatrix=JointModel::converted(ar);m.slotMatrix=JointModel::converted(sl);
        if(!JointModel::inherited(m.arcInit,m.arcMatrix,ar)||!JointModel::inherited(m.slotInit,m.slotMatrix,sl))return 4;
    }
    Seq p(n);iota(p.begin(),p.end(),0);
    size_t permutations=0,feasible=0,checks=0;
    double optimum=0;
    do{
        ++permutations;
        Sol s=eval(p);if(s.bill>capB)continue;
        ++feasible;optimum=max(optimum,score(s));
        auto a=m.arcInit,d=m.slotInit;PairBudget B;int last=n,S=0;L fixed=0;
        cpp_int numerator=cpp_int(T)*s.arcs.gain*capB*500000
                         -cpp_int(T)*s.arcs.risk*m.H*capB
                         -cpp_int(T)*s.bill*m.H*500000;
        cpp_int den=cpp_int(m.H)*capB*500000;
        auto chk=[&](){
            ++checks;
            if(cpp_int(fixed+a.score+d.score+m.constant)<numerator/den+(numerator%den>0)){
                cerr<<"linear bound violated at prefix "<<checks<<" route";for(int j:p)cerr<<" "<<j+1;cerr<<"\n";exit(5);
            }
            if(B.lower>s.bill){cerr<<"bill bound violated\n";exit(6);}
        };
        chk();
        for(int t=0;t<n;++t){
            int j=p[t];
            if(Hi[j]>criticalLeft(B.active,t)||(preds[j]&B.active).any()||B.next(j)>s.bill){cerr<<"prefix feasibility gate violated\n";return 7;}
            auto at=a.reverse(last),dt=d.forward(t);
            if(a.penalty(last,j,at)>=astra_inc::INF||d.penalty(j,t,dt)>=astra_inc::INF){cerr<<"false forbidden forced matching\n";return 8;}
            L ar=m.arcActual(last,j,last==n?0:S-c.O[last],t-1),sl=m.slotActual(j,t,S);
            if(ar==astra_inc::FORBIDDEN||sl==astra_inc::FORBIDDEN)return 9;
            fixed+=ar+sl;
            if(!a.force(last,j,at)||!d.force(j,t,dt))return 10;
            B.take(j);S+=c.O[j];last=j;
            chk();
            if(rebuild&&t+1<n){
                auto rs=rebuildConditional(m,a,d,B.active,t+1,S,last,1e50);
                if(rs!=RebuildResult::success){cerr<<"false conditional infeasibility\n";return 13;}
                chk();
            }
        }
        // Terminal dummy arc's outgoing price cancels final slot.
        L fin=m.arcActual(last,n,S-c.O[last],n-1);
        if(fin==astra_inc::FORBIDDEN)return 11;
        fixed+=fin;
        auto at=a.reverse(last);if(!a.force(last,n,at))return 12;
        chk();
    }while(next_permutation(p.begin(),p.end()));
    cout<<permutations<<" "<<feasible<<" "<<checks<<" "<<setprecision(12)<<optimum<<" "<<m.ubScore(m.rootTop)<<" "<<mu<<" "<<seed<<"\n";
}
