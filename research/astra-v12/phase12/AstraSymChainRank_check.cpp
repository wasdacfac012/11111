// Exact small-case verifier for the chain regret + rank dual model.
// g++ -O3 -std=c++17 AstraChainRank_check.cpp -o chain_rank_check
#include "chain_sym_rank_joint.hpp"
int main(int argc,char**argv){
    using namespace astra_chainrank;
    AstraTextReader rd;if(!rd.load()||!rd.finish()||n<2||n>10)return 2;
    initPairCost();chainpair::Model cm;cm.build();
    ChainRankJointModel m;L mu=argc>1?atoll(argv[1]):M;int seed=argc>2?atoi(argv[2]):123;
    bool rebuild=argc>3&&atoi(argv[3])!=0;
    if(!m.build(cm,{},mu,1.0,0,min(n,4)))return 3;
    Match head(n+1);
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)
        head.w[i][j]=(*m.arcMatrix)(i,j)==astra_inc::FORBIDDEN?-inf:(*m.arcMatrix)(i,j);
    head.u=m.arcInit.u;head.v=m.arcInit.v;for(L&z:head.u)z=-z;for(L&z:head.v)z=-z;
    m.initSmooth(6,head);
    auto x=opt.x;mt19937 rng(seed);int off=(n+1)*m.nb;
    for(int i=0;i<n;++i)for(int b=0;b<m.nb;++b){
        x[i*m.nb+b]=(int(rng()%1000)-500)*.0004;
        x[off+i*m.nb+b]=(int(rng()%1000)-500)*.0004;
    }
    for(int r=opt.r0;r<opt.dim;++r)x[r]=(rng()%200)*.001;
    Match a(n+1),d(n);m.exactCheck(x,a,d,m.price,m.slope,m.shift);
    m.rootTop=a.score+d.score;m.arcMatrix=JointModel::converted(a);m.slotMatrix=JointModel::converted(d);
    if(!JointModel::inherited(m.arcInit,m.arcMatrix,a)||!JointModel::inherited(m.slotInit,m.slotMatrix,d))return 4;
    Seq p(n);iota(p.begin(),p.end(),0);
    size_t permutations=0,feasible=0,checks=0;double optimum=0;
    do{
        ++permutations;Sol sol=eval(p);if(sol.bill>capB)continue;
        ++feasible;optimum=max(optimum,score(sol));
        auto A=m.arcInit,D=m.slotInit;chainpair::Prefix cp(cm);
        PairBudget pair;int last=n;I64 rlast=0,regretTotal=0;L fixed=0;
        // n<=10 bounds guarantee numerator and denominator fit __int128.
        Z numerator=Z(T)*sol.arcs.gain*capB*500000-Z(T)*sol.arcs.risk*m.H*capB-Z(T)*sol.bill*m.H*500000;
        Z den=Z(m.H)*capB*500000,threshold=numerator/den+(numerator%den>0);
        auto chk=[&](){
            ++checks;
            if(Z(fixed+A.score+D.score+m.constant)<threshold){cerr<<"underbound prefix\n";exit(5);}
            if(cp.lower()>sol.bill||pair.lower>sol.bill){cerr<<"bad bill LB\n";exit(6);}
        };
        chk();
        for(int t=0;t<n;++t){
            int j=p[t];if(cp.next(j)>sol.bill||pair.next(j)>sol.bill)return 7;
            I64 r=m.taskRegret(j,cp.progress);if(r>=routing::INF)return 8;
            L ar=m.arcActual(last,j,t-1,rlast,r),sl=m.slotActual(j,t);
            auto at=A.reverse(last),dt=D.forward(t);
            if(ar==astra_inc::FORBIDDEN||sl==astra_inc::FORBIDDEN||!A.force(last,j,at)||!D.force(j,t,dt))return 9;
            fixed+=ar+sl;rlast=r;regretTotal+=r;last=j;pair.take(j);if(!cp.take(j))return 10;chk();
            if(rebuild&&t+1<n){
                int first=t+1,crit=criticalLeft(pair.active,first);
                auto NA=make_shared<Matrix>(n+1),ND=make_shared<Matrix>(n);
                chainpair::RegretRankModel rm(*m.regret);
                for(int i:A.rows)for(int k:A.cols){
                    if(i==last){
                        if(k==n||Lo[k]>first||Hi[k]>crit||(preds[k]&pair.active).any()||cp.next(k)>capB||pair.next(k)>capB)continue;
                        I64 nr=m.taskRegret(k,cp.progress);
                        (*NA)(i,k)=m.arcActual(i,k,t,rlast,nr);
                        (*ND)(k,first)=m.slotActual(k,first);
                    }else (*NA)(i,k)=m.conditionalArc(i,k,first,cp.progress);
                }
                for(int k:D.rows){
                    auto h=rm.slot(k,&cp.progress);if(!h.possible)continue;
                    for(int pos:D.cols)if(pos>first&&pos>=h.low&&pos<=h.high)(*ND)(k,pos)=m.slotActual(k,pos);
                }
                NA->prepare();ND->prepare();A.matrix=NA;D.matrix=ND;
                if(!A.solve_remaining()||!D.solve_remaining()){cerr<<"false conditional infeasibility\n";return 13;}
                chk();
            }
        }
        if(regretTotal!=2*(sol.bill-cm.initialRemaining-fixedBill))return 11;
        fixed+=m.arcActual(last,n,n-1,rlast,0);
        auto at=A.reverse(last);if(!A.force(last,n,at))return 12;chk();
    }while(next_permutation(p.begin(),p.end()));
    cout<<permutations<<" "<<feasible<<" "<<checks<<" "<<setprecision(12)<<optimum<<" "<<m.ubScore(m.rootTop)<<" "<<mu<<" "<<seed<<"\n";
}
