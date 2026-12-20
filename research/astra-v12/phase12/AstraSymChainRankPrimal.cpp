// V12 candidate: chain-pair exact billing regret + rank-synchronized
// double assignment. Separate experimental executable; not frozen A/B.
// g++ -O3 -std=c++17 -march=native AstraChainRankPrimal.cpp -o chain_rank_primal
// CLI: chain_rank_primal auto LIMIT SEED [mode 0=exact, 1=rollout only, 2=half-depth conditional rebuild]
#include "chain_sym_rank_joint.hpp"
#define main astra_old_primal_main
#include "AstraPrimal.cpp"
#undef main
namespace astra_chainrank {
struct ChainNode {
    Assignment a,d;
    PairBudget pair;
    chainpair::Prefix cp;
    Seq prefix;
    int last=n;
    I64 lastRegret=0;
    L fixed=0;
    explicit ChainNode(const chainpair::Model&m):cp(m){}
    L bound()const{return fixed+a.score+d.score;}
};
struct ChainChoice{int j;L ar,sl,loss;I64 regret;double priority;};
struct ChainAlt{
    shared_ptr<ChainNode> parent;
    shared_ptr<astra_inc::Tree> at,dt;
    ChainChoice q;double priority;
    uint64_t serial;
    bool operator<(const ChainAlt&o)const{return priority<o.priority||(priority==o.priority&&serial>o.serial);}
};
bool takeChain(ChainNode&x,const ChainChoice&q,const astra_inc::Tree&at,const astra_inc::Tree&dt){
    int t=x.prefix.size();
    if(!x.cp.take(q.j)||!x.a.force(x.last,q.j,at)||!x.d.force(q.j,t,dt))return false;
    x.pair.take(q.j);x.prefix.push_back(q.j);x.last=q.j;x.lastRegret=q.regret;x.fixed+=q.ar+q.sl;
    return true;
}
template<class CB> void legalHeads(const ChainRankJointModel&m,const ChainNode&x,CB cb){
    int t=x.prefix.size(),crit=criticalLeft(x.pair.active,t),k=m.chain->chains.size();
    for(int a=0;a<k;++a){
        int z=x.cp.progress[a];if(z>=(int)m.chain->chains[a].size())continue;
        int j=m.chain->chains[a][z];
        if(Lo[j]>t||Hi[j]>crit||(preds[j]&x.pair.active).any())continue;
        if(x.pair.next(j)>capB||x.cp.next(j)>capB)continue;
        I64 r=m.taskRegret(j,x.cp.progress);if(r>=routing::INF)continue;
        L ar=m.arcActual(x.last,j,t-1,x.lastRegret,r),sl=m.slotActual(j,t);
        if(ar==astra_inc::FORBIDDEN||sl==astra_inc::FORBIDDEN)continue;
        cb(j,ar,sl,r);
    }
}
Seq chainRoll(const ChainRankJointModel&m,const ChainNode&node,double noise,double pressure,double end){
    ChainNode x=node;int k=m.chain->chains.size();
    while((int)x.prefix.size()<n){
        if((x.prefix.size()&31)==0&&sec()>end)return {};
        int pick=-1;I64 rr=0;
        double best=-1e100;
        legalHeads(m,x,[&](int j,L ar,L sl,I64 r){
            // Retain the parent's residual dual, but not its future
            // alternating paths. Head-only scans cost O(k²) per step.
            double val=(ar+sl-node.a.v[j]-node.d.u[j])/double(T);
            val-=pressure*max<I64>(0,x.cp.next(j)-x.cp.lower())*invB;
            val+=noise*(unit()-.5)/n;
            if(val>best){best=val;pick=j;rr=r;}
        });
        if(pick<0||!x.cp.take(pick))return {};
        x.pair.take(pick);x.prefix.push_back(pick);x.last=pick;x.lastRegret=rr;
    }
    return x.prefix;
}
struct ChainExpansion{shared_ptr<astra_inc::Tree> at,dt;vector<ChainChoice> choices;};
ChainExpansion expandChain(const ChainRankJointModel&m,const ChainNode&x){
    int t=x.prefix.size();ChainExpansion ex;
    ex.at=make_shared<astra_inc::Tree>(x.a.reverse(x.last));
    ex.dt=make_shared<astra_inc::Tree>(x.d.forward(t));
    exactNodes++;
    legalHeads(m,x,[&](int j,L ar,L sl,I64 r){
        L pa=x.a.penalty(x.last,j,*ex.at),pd=x.d.penalty(j,t,*ex.dt);
        if(pa>=astra_inc::INF||pd>=astra_inc::INF)return;
        L loss=x.a.weight(x.last,j)-ar+x.d.weight(j,t)-sl+pa+pd;
        double extra=m.mu>M?.1*max<I64>(0,x.cp.next(j)-x.cp.lower())/max(1.,double(capB-x.cp.lower())):0;
        ex.choices.push_back({j,ar,sl,loss,r,-loss/double(T)-extra});
    });
    sort(ex.choices.begin(),ex.choices.end(),[](auto a,auto b){return a.priority>b.priority||(a.priority==b.priority&&a.j<b.j);});
    return ex;
}
RebuildResult chainCondition(const ChainRankJointModel&m,ChainNode&x,double end){
    int first=x.prefix.size();if(first<=0||first>=n)return RebuildResult::abort;
    auto A=make_shared<Matrix>(n+1),D=make_shared<Matrix>(n);
    // Current last row and first position column have exact known progress.
    legalHeads(m,x,[&](int j,L ar,L sl,I64){(*A)(x.last,j)=ar;(*D)(j,first)=sl;});
    for(int i:x.a.rows)if(i!=x.last){
        if(sec()>end)return RebuildResult::abort;
        for(int j:x.a.cols)(*A)(i,j)=m.conditionalArc(i,j,first,x.cp.progress);
    }
    chainpair::RegretRankModel rm(*m.regret);
    for(int j:x.d.rows){
        if(sec()>end)return RebuildResult::abort;
        auto h=rm.slot(j,&x.cp.progress);
        if(!h.possible)continue;
        for(int t:x.d.cols)if(t>first&&t>=h.low&&t<=h.high)(*D)(j,t)=m.slotActual(j,t);
    }
    Assignment a=x.a,d=x.d;a.matrix=A;d.matrix=D;a.overlay.clear();d.overlay.clear();a.overlay_row=d.overlay_row=-1;
    A->prepare();D->prepare();
    if(!a.solve_remaining()||!d.solve_remaining())return RebuildResult::impossible;
    x.a=move(a);x.d=move(d);return RebuildResult::success;
}
void chainSearch(const ChainRankJointModel&m,double end,bool adaptive=false){
    ChainNode root(*m.chain);root.a=m.arcInit;root.d=m.slotInit;
    rootUpper=m.ubScore(root.bound());
    double gapSlope=.003/max(1,n);if(bestScore>0&&rootUpper>bestScore)gapSlope=max(.000001,log(rootUpper/bestScore)/n);
    priority_queue<ChainAlt> todo;uint64_t serial=0;
    size_t cap=min<size_t>(1024,(10U<<20)/max<size_t>(1,90*n+4096));
    bool tried=false;
    auto descend=[&](ChainNode x){
        while((int)x.prefix.size()<n&&sec()<end){
            if(adaptive&&!tried&&(int)x.prefix.size()==n/2&&sec()<end-.20){
                tried=true;L old=x.bound();auto result=chainCondition(m,x,end-.08);
                if(result==RebuildResult::impossible)return;
                if(result==RebuildResult::success){rebuildCount++;rebuildReduction+=(old-x.bound())/double(T);}
            }
            auto ex=expandChain(m,x);if(ex.choices.empty())return;
            if(ex.choices.size()>1&&todo.size()<cap){
                auto p=make_shared<ChainNode>(x);
                for(int k=1;k<min<int>(4,ex.choices.size())&&todo.size()<cap;k++){
                    auto q=ex.choices[k];
                    double pri=(x.bound()-q.loss)/double(T)-gapSlope*(n-x.prefix.size()-1);
                    todo.push({p,ex.at,ex.dt,q,pri,serial++});
                }
            }
            if(!takeChain(x,ex.choices.front(),*ex.at,*ex.dt))return;
        }
        if(legal(x.prefix)){
            completedExact++;double v=score(eval(x.prefix));if(firstExact<0)firstExact=v;submit(x.prefix);
        }
    };
    for(int k=0;k<6&&sec()<end-.04;k++){
        auto p=chainRoll(m,root,k*.12,k%3*.10,end-.02);rootRolls++;if(!p.empty())submit(p);
    }
    descend(root);
    while(!todo.empty()&&sec()<end){
        auto a=todo.top();todo.pop();ChainNode x=*a.parent;
        if(!takeChain(x,a.q,*a.at,*a.dt))continue;
        if(sec()<end-.025){
            auto p=chainRoll(m,x,.08,.08,end-.02);rootRolls++;if(!p.empty())submit(p);
        }
        descend(move(x));
    }
}
int runChain(int argc,char**argv){
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    if(argc>2)limit=min(4.04,max(.15,atof(argv[2])));
    if(argc>3)rngState=strtoull(argv[3],nullptr,10);if(!rngState)rngState=1;
    int mode=argc>4?atoi(argv[4]):0;
    initPairCost();
    bootstrap(min(.25,limit*.15));double seedScore=bestScore;
    int kk=0;double plain=0,buildTime=0,rankUB=0;
    if(n>1&&sec()<limit-.1){
        try{
            auto model=make_unique<chainpair::Model>();model->build();kk=model->chains.size();
            if(kk<=32||n<=220){
                ChainRankJointModel m;
                L mu=minBill<=capB&&double(capB-minBill)*invB<.025?8*M:M;
                double t=sec();
                if(m.build(*model,bestPath,mu,min(2.1,limit*.55),8,24)){
                    buildTime=sec()-t;plain=m.ubScore(m.unpricedTop);rankUB=m.ubScore(m.rootTop);rootUpper=rankUB;
                    // No full rank-mode list is needed after integer matrices
                    // have been frozen. Free it before storing branch states.
                    vector<uint16_t>().swap(m.code);vector<L>().swap(m.val);vector<uint32_t>().swap(m.offset);opt=Smooth{};
                    if(mode==1){
                        ChainNode root(*model);root.a=m.arcInit;root.d=m.slotInit;
                        while(sec()<limit-.03){
                            auto p=chainRoll(m,root,unit()*.8,unit()*.4,limit-.02);rootRolls++;if(!p.empty())submit(p);
                        }
                    }else if(sec()<limit-.05)chainSearch(m,limit-.03,mode==2);
                }
            }
        }catch(const exception&e){cerr<<"chain rank model skipped: "<<e.what()<<'\n';}
    }
    if(bestPath.empty()&&sec()<limit-.01)bootstrap(limit-.01);
    if(!bestPath.empty())for(int i=0;i<n;++i)cout<<bestPath[i]+1<<(i+1==n?'\n':' ');
    cerr<<setprecision(12)<<"symchainrank seed="<<seedScore<<" final="<<bestScore<<" plainUB="<<plain<<" rankUB="<<rankUB
        <<" chains="<<kk<<" modelTime="<<buildTime<<" firstExact="<<firstExact<<" nodes="<<exactNodes
        <<" completions="<<completedExact<<" rebuilds="<<rebuildCount<<" logReduction="<<rebuildReduction<<" rollouts="<<rootRolls<<" sec="<<sec()<<"\n";
    return bestPath.empty()?3:0;
}
}
int main(int argc,char**argv){try{return astra_chainrank::runChain(argc,argv);}catch(const exception&e){cerr<<e.what()<<'\n';return 2;}}
