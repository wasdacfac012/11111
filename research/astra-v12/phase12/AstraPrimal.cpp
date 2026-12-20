// V12 independent single-ended conditional assignment primal constructor.
// g++ -O3 -std=c++17 -march=native AstraPrimal.cpp -o astra_primal
// Usage astra_primal [auto] [seconds=3.98] [seed=15076213] [mode=0]
// mode 0: conditional assignment search, 1: budget/window scaffold only,
// mode 2: root reduced cost rollout only, 3: exact loss without price fitting,
// mode 4: exact conditional two-step lookahead (top 3).
// modes 5/6: rank-synchronized pricing, one/two steps.
// modes 7/8: combined cumulative/rank pricing, one/two steps.
// modes 9/10: prefix-conditioned cumulative interval rebuild, mass/rank.
// stdout always only a validated feasible permutation, if found.
#include "conditional_model.hpp"
#include "chain_pair_budget.hpp"
namespace astra_primal {
inline uint64_t rngState=15076213;
inline uint32_t rnd(){rngState^=rngState>>12;rngState^=rngState<<25;rngState^=rngState>>27;return (rngState*2685821657736338717ULL)>>32;}
inline double unit(){return (rnd()+.5)/4294967296.;}
inline double limit=3.98;
inline Seq bestPath,minPath;
inline unique_ptr<chainpair::Model> chainModel;
inline Sol bestSol;
inline I64 minBill=INF;
inline double bestScore=-1;
inline int accepted=0,exactNodes=0,completedExact=0,rootRolls=0,rebuildCount=0;
inline double rebuildReduction=0;
inline double firstExact=-1, rootUpper=0;
void submit(const Seq &p){
    auto x=eval(p);if(x.bill<minBill){minBill=x.bill;minPath=p;}
    if(x.bill>capB)return;
    double s=score(x);
    if(s>bestScore+1e-12){bestScore=s;bestSol=x;bestPath=p;accepted++;}
}

// Exact minimum bill repair by steepest monotone one-job insertion.
// Only used to obtain a legal budget witness, never advertised as global.
void repairBill(Seq p,double end){
    if((int)p.size()!=n)return;
    I64 bill=eval(p).bill;
    if(bill<=capB){submit(p);return;}
    while(sec()<end){
        int aBest=-1,bBest=-1;I64 deltaBest=0;
        for(int a=0;a<n;++a){
            int j=p[a];I64 delta=0;
            for(int b=a+1;b<n&&b<=Hi[j];++b){
                int k=p[b];
                if(Lo[k]>=b||succs[j][k])break;
                delta+=job[k].tok*job[j].fee-job[j].tok*job[k].fee;
                if(delta<deltaBest){deltaBest=delta;aBest=a;bBest=b;}
            }
            delta=0;
            for(int b=a-1;b>=0&&b>=Lo[j];--b){
                int k=p[b];
                if(Hi[k]<=b||preds[j][k])break;
                delta+=job[j].tok*job[k].fee-job[k].tok*job[j].fee;
                if(delta<deltaBest){deltaBest=delta;aBest=a;bBest=b;}
            }
        }
        if(aBest<0)break;
        if(aBest<bBest)rotate(p.begin()+aBest,p.begin()+aBest+1,p.begin()+bBest+1);
        else rotate(p.begin()+bBest,p.begin()+aBest,p.begin()+aBest+1);
        bill+=deltaBest;
        if(bill<=capB){submit(p);return;}
    }
    submit(p);
}

// Forward and reverse Hall-safe single-route scaffold. Weight cost using
// unavoidable pair damage, Smith slope and unlock pressure, not historical
// solutions. These are seeds, not the assignment search itself.
Seq scaffold(bool fromLeft,int scheme,double costWeight,double noise){
    PairBudget B;Seq p;int last=n;
    double H=max(1.,Q+80000.*(n-1));
    bitset<Max> active=B.active;
    vector<double> ratio(n),group(n);
    for(int j=0;j<n;++j){ratio[j]=double(job[j].tok)/max<I64>(1,job[j].fee);}
    for(int t=0;t<n;t++){
        int pos=fromLeft?t:n-1-t;
        int crit=fromLeft?criticalLeft(active,pos):criticalRight(active,pos);
        double mx=-1e100;int pick=-1;
        for(int j=0;j<n;++j)if(active[j]){
            if(Lo[j]>pos||Hi[j]<pos)continue;
            if(fromLeft?(Hi[j]>crit||(preds[j]&active).any()):(Lo[j]<crit||(succs[j]&active).any()))continue;
            auto a=fromLeft?arc[last][j]:arc[j][last];
            double reward=n*(a.gain/H-a.risk/500000.);
            double damage=double(B.next(j,fromLeft)-B.lower)*n*invB;
            double priority= (fromLeft?-1:1)*log1p(ratio[j]);
            double val=reward-costWeight*damage;
            if(scheme==1)val=priority*.9+reward*.03;
            if(scheme==2)val=-damage+priority*.08+reward*.014;
            if(scheme==3)val=-(fromLeft?Hi[j]-pos:pos-Lo[j])/(1.+n)*2-damage*.2+reward*.03;
            if(scheme==4){
                // Aggregate every not-yet-fixed successor/predecessor in the
                // first available closure; chain unlock affects Smith priority.
                I64 o=job[j].tok,pv=job[j].fee;
                auto need=fromLeft?succs[j]&active:preds[j]&active;
                for(int k=0;k<n;++k)if(need[k]){
                    auto req=(fromLeft?preds[k]:succs[k])&active;
                    if(req.count()<=2){o+=job[k].tok;pv+=job[k].fee;}
                }
                val=(fromLeft?-1:1)*log1p(double(o)/pv)-.12*damage+reward*.03;
            }
            // A feasible lower bound is a gate whenever any such candidate
            // exists; otherwise continue to produce a repairable ordering.
            if(B.next(j,fromLeft)>capB)val-=1000;
            val+=noise*(unit()-.5);
            if(val>mx){mx=val;pick=j;}
        }
        if(pick<0)return {};
        p.push_back(pick);last=pick;B.take(pick,fromLeft);active.reset(pick);
    }
    if(!fromLeft)reverse(p.begin(),p.end());
    return p;
}
void bootstrap(double end){
    if(n==1){submit({0});return;}
    for(int scheme:{1,2,3,4,0})for(bool left:{true,false}){
        if(sec()>=end)break;
        submit(scaffold(left,scheme,0.8,0));
    }
    for(double w:{0.,.25,.6,1.,2.,4.,8.,16.,32.,64.})for(bool left:{true,false}){
        if(sec()>=end)break;submit(scaffold(left,0,w,0));
    }
    if(bestPath.empty()&&!minPath.empty())repairBill(minPath,min(end,sec()+.12));
    int turn=0;
    while(sec()<end){
        double w=exp((unit()*2-1)*2+.85);
        int scheme=bestPath.empty()?1+(rnd()%4):0;
        submit(scaffold((rnd()&1)!=0,scheme,w,.1+unit()*.8));
        if(bestPath.empty()&&turn%8==7&&!minPath.empty())repairBill(minPath,min(end,sec()+.035));
        ++turn;
    }
}

struct Node {
    Assignment a,d;
    PairBudget budget;
    optional<chainpair::Prefix> chain;
    Seq prefix;
    int last=n,s=0;
    L fixed=0;
    // sum of actual prefix upper weights and both unconditioned remainder assignments
    L bound()const{return fixed+a.score+d.score;}
};
struct Choice {
    int j;L ar,sl,loss;double priority;
};
struct Alt {
    shared_ptr<Node> parent;
    shared_ptr<astra_inc::Tree> aTree,dTree;
    Choice choice;double priority;
    uint64_t serial;
    bool operator<(const Alt&o)const{return priority<o.priority||(priority==o.priority&&serial>o.serial);}
};

inline double adjusted(const Node&x, const Choice&q,int remaining,double gapSlope){
    // Heuristic completion value only: subtract observed relaxation gap
    // proportional to number of unfixed tasks. Bound remains x.bound()-q.loss.
    return (x.bound()-q.loss)/double(T)-gapSlope*remaining;
}

bool take(Node &x,const Choice&q,const astra_inc::Tree&at,const astra_inc::Tree&dt){
    int t=x.prefix.size(),j=q.j;
    if(x.chain&&!x.chain->take(j))return false;
    if(!x.a.force(x.last,j,at)||!x.d.force(j,t,dt))return false;
    x.fixed+=q.ar+q.sl;
    x.budget.take(j);x.prefix.push_back(j);x.last=j;x.s+=c.O[j];
    return true;
}

// Root-dual rollout (O(n²)): exact actual bucket costs minus root dual
// row/column opportunity prices. No residual alternating paths here.
// Prefix is present if supplied; completed path always re-evaluated exactly.
template<class Model> Seq rootRoll(const Model&m,double noise,double pressure,Seq pre={}){
    PairBudget B;int last=n,s=0;optional<chainpair::Prefix> cp;
    if(chainModel)cp.emplace(*chainModel);
    for(int j:pre){if(cp&&!cp->take(j))return {};B.take(j);last=j;s+=c.O[j];}
    for(int t=pre.size();t<n;t++){
        int critical=criticalLeft(B.active,t);
        double mx=-1e100;int pick=-1;
        for(int j=0;j<n;++j)if(B.active[j]&&Lo[j]<=t&&Hi[j]<=critical&&!(preds[j]&B.active).any()){
            if(B.next(j)>capB||(cp&&cp->next(j)>capB))continue;
            L ar=actualArc(m,last,j,last==n?0:s-c.O[last],t-1),sl=m.slotActual(j,t,s);
            if(ar==astra_inc::FORBIDDEN||sl==astra_inc::FORBIDDEN)continue;
            double val=(ar+sl-m.arcInit.v[j]-m.slotInit.u[j])/double(T);
            val-=pressure*(B.next(j)-B.lower)*invB;
            val+=noise*(unit()-.5)/n;
            if(val>mx){mx=val;pick=j;}
        }
        if(pick<0)return {};
        pre.push_back(pick);last=pick;s+=c.O[pick];B.take(pick);
        if(cp&&!cp->take(pick))return {};
    }
    return pre;
}

template<class Model> void candidateSearch(const Model&m,double end,bool lookahead=false,bool adaptive=false){
    Node root;root.a=m.arcInit;root.d=m.slotInit;
    if(chainModel)root.chain.emplace(*chainModel);
    rootUpper=m.ubScore(root.bound());
    if(!bestPath.empty()){
        // Observed (linearized) relaxation gap per task, for branch priority.
        // Use only heuristic queue ordering; pruning remains safe pair LB.
    }
    double gapSlope=.003/max(1,n);
    if(bestScore>0&&rootUpper>bestScore)gapSlope=max(.000001,log(rootUpper/bestScore)/n);
    priority_queue<Alt> todo;
    uint64_t serial=0;
    const size_t maxQueue= min<size_t>(2048, (12U<<20)/max<size_t>(1,96*n+4096)); // shared parent accounting is conservative
    auto enqueue=[&](const shared_ptr<Node>& x,const shared_ptr<astra_inc::Tree>&at,
                     const shared_ptr<astra_inc::Tree>&dt,const vector<Choice>& list){
        // Exact upper-bound branch ordering is converted into estimated
        // complete-route value. Truncation only affects heuristic coverage.
        for(int k=1;k<(int)list.size()&&k<=3;k++){
            if(todo.size()>=maxQueue)return;
            auto q=list[k];
            double p=adjusted(*x,q,n-(int)x->prefix.size()-1,gapSlope);
            todo.push({x,at,dt,q,p,serial++});
        }
    };
    struct Expansion {
        shared_ptr<astra_inc::Tree> aTree,dTree;
        vector<Choice> choices;
    };
    auto expand=[&](const Node &x)->Expansion{
        Expansion ex;
        int t=x.prefix.size(),crit=criticalLeft(x.budget.active,t);
        ex.aTree=make_shared<astra_inc::Tree>(x.a.reverse(x.last));
        ex.dTree=make_shared<astra_inc::Tree>(x.d.forward(t));
        exactNodes++;
        ex.choices.reserve(x.a.rows.size());
        for(int j=0;j<n;++j)if(x.budget.active[j]&&Lo[j]<=t&&Hi[j]<=crit&&!(preds[j]&x.budget.active).any()){
            if(x.budget.next(j)>capB||(x.chain&&x.chain->next(j)>capB))continue;
            L ar=actualArc(m,x.last,j,x.last==n?0:x.s-c.O[x.last],t-1),sl=m.slotActual(j,t,x.s);
            if(ar==astra_inc::FORBIDDEN||sl==astra_inc::FORBIDDEN)continue;
            L pa=x.a.penalty(x.last,j,*ex.aTree),pd=x.d.penalty(j,t,*ex.dTree);
            if(pa>=astra_inc::INF||pd>=astra_inc::INF)continue;
            L loss=x.a.weight(x.last,j)-ar+x.d.weight(j,t)-sl+pa+pd;
            double slack=double(capB-x.budget.lower);
            double damage=(x.budget.next(j)-x.budget.lower);
            double extra=m.mu>M?.1*damage/max(1.,slack):0.0;
            ex.choices.push_back({j,ar,sl,loss,-loss/double(T)-extra});
        }
        sort(ex.choices.begin(),ex.choices.end(),[](const Choice&a,const Choice&b){return a.priority>b.priority||(a.priority==b.priority&&a.j<b.j);});
        return ex;
    };
    int rebuiltMask=0;
    auto descend=[&](Node x)->bool{
        Expansion ex;
        bool cached=false;
        while((int)x.prefix.size()<n){
            if(sec()>end)return false;
            int t=x.prefix.size();
            int stage=t==n/4?1:t==n/2?2:t==3*n/4?4:0;
            if(adaptive&&stage&&!(rebuiltMask&stage)&&t>0&&sec()<end-.15){
                rebuiltMask|=stage;
                L old=x.bound();
                auto how=rebuildConditional(m,x.a,x.d,x.budget.active,t,x.s,x.last,end-.08);
                if(how==RebuildResult::impossible)return false;
                if(how==RebuildResult::success){
                    rebuildCount++;rebuildReduction+=(old-x.bound())/double(T);
                    cached=false;
                }
            }
            if(!cached)ex=expand(x);
            cached=false;
            if(ex.choices.empty())return false;
            int chosen=0;
            optional<Node> bestChild;
            Expansion bestExpansion;
            if(lookahead&&t+1<n&&ex.choices.size()>1){
                // Solve actual conditional arc/position opportunities for the
                // next two tasks. This jointly prices two consecutive choices,
                // not two independent optimistic matchings of the same state.
                double val=-1e100;
                int K=min<int>(3,ex.choices.size());
                for(int k=0;k<K&&sec()<end;k++){
                    Node child=x;
                    if(!take(child,ex.choices[k],*ex.aTree,*ex.dTree))continue;
                    auto nx=expand(child);
                    if(nx.choices.empty())continue;
                    double v=ex.choices[k].priority+nx.choices.front().priority;
                    if(v>val){val=v;chosen=k;bestChild=move(child);bestExpansion=move(nx);}
                }
            }
            if(chosen)swap(ex.choices[0],ex.choices[chosen]);
            if(ex.choices.size()>1&&todo.size()<maxQueue){
                enqueue(make_shared<Node>(x),ex.aTree,ex.dTree,ex.choices);
            }
            if(bestChild){
                x=move(*bestChild);ex=move(bestExpansion);cached=true;
            }else if(!take(x,ex.choices.front(),*ex.aTree,*ex.dTree))return false;
        }
        if(!legal(x.prefix))return false;
        completedExact++;
        double value=score(eval(x.prefix));if(firstExact<0)firstExact=value;
        submit(x.prefix);
        return true;
    };
    descend(root);
    while(!todo.empty()&&sec()<end){
        Alt a=todo.top();todo.pop();
        Node x=*a.parent;
        if(!take(x,a.choice,*a.aTree,*a.dTree))continue;
        // Try a cheap completion before the exact descent. If compatible,
        // this yields usable complete paths even with a small time remainder.
        if(sec()+.025<end&&x.prefix.size()<(size_t)n/2){
            Seq p=rootRoll(m,.08,0,x.prefix);++rootRolls;
            if(!p.empty())submit(p);
        }
        descend(move(x));
    }
}

int run(int argc,char**argv){
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    if(argc>2)limit=min(4.04,max(.15,atof(argv[2])));
    if(argc>3)rngState=strtoull(argv[3],nullptr,10);
    if(!rngState)rngState=1;
    int mode=argc>4?atoi(argv[4]):0;
    initPairCost();
    bootstrap(min(.26,limit*.16));
    if(n>1&&mode!=1&&edges>n/2&&sec()<limit-.20){
        try{
            auto cmod=make_unique<chainpair::Model>();cmod->build();
            if(cmod->chains.size()<=32)chainModel=move(cmod);
        }catch(const exception&e){cerr<<"chain projection skipped: "<<e.what()<<'\n';}
    }
    if(n>1&&mode!=1&&sec()<limit-.08){
        // Use large budget multiplier only when the cost witness is itself
        // near B; this selection is independent of the input identity.
        L mu=minBill<=capB&&double(capB-minBill)*invB<.025?8*M:M;
        auto solveModel=[&](auto&m){
            bool ready=false;
            if constexpr(is_same_v<decay_t<decltype(m)>,RankJointModel>){
                if(mode==7||mode==8)ready=m.buildCombined(bestPath,mu,min(1.85,limit*.47),8);
                else ready=m.build(bestPath,mu,min(1.05,limit*.31),8);
            }else ready=m.build(bestPath,mu,min(1.05,limit*.31),mode==3?0:8);
            if(ready){
                rootUpper=m.ubScore(m.rootTop);
                for(int k=0;k<6&&sec()<limit-.06;k++){
                    Seq p=rootRoll(m,k?(.05+k*.1):0,k%3*.12);++rootRolls;
                    if(!p.empty())submit(p);
                }
                if(mode!=2&&sec()<limit-.035)candidateSearch(m,limit-.035,mode==4||mode==6||mode==8,mode==9||mode==10);
                while(mode==2&&sec()<limit-.015){
                    Seq p=rootRoll(m,unit()*.85,unit()*.5);++rootRolls;
                    if(!p.empty())submit(p);
                }
            }
        };
        try{
            if((mode>=5&&mode<=8)||mode==10){RankJointModel m;solveModel(m);}
            else{JointModel m;solveModel(m);}
        }catch(const exception&e){cerr<<"joint model skipped: "<<e.what()<<'\n';}
    }
    // If no feasible witness was obtained, continue pure cost repair until
    // the deadline. An infeasible permutation is intentionally not emitted.
    if(bestPath.empty()&&sec()<limit-.01)bootstrap(limit-.01);
    if(!bestPath.empty()){
        for(int i=0;i<n;++i)cout<<bestPath[i]+1<<(i+1==n?'\n':' ');
    }
    cerr<<setprecision(12)<<"primal score="<<bestScore<<" rootUB="<<rootUpper
        <<" minBill="<<minBill<<" B="<<capB<<" firstExact="<<firstExact
        <<" exactNodes="<<exactNodes<<" exactCompletions="<<completedExact
        <<" rebuilds="<<rebuildCount<<" logBoundReduction="<<rebuildReduction<<" rollouts="<<rootRolls<<" accepted="<<accepted<<" sec="<<sec()<<'\n';
    return bestPath.empty()?3:0;
}
}
int main(int argc,char**argv){
    try{return astra_primal::run(argc,argv);}
    catch(const exception&e){cerr<<e.what()<<'\n';return 2;}
}
