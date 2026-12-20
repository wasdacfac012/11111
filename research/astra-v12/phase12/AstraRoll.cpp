// V12 witness-preserving policy rollout over dual-conditioned successors.
// Independent warm-start research executable, same-instance stage input only.
// Build: g++ -O3 -std=c++17 -march=native AstraRoll.cpp -o astra_roll
// CLI: astra_roll auto seconds seed witness_file [mode]
// Use '-' for no warm witness. A valid witness is never overwritten by a
// worse/invalid rollout. The experiment harness can generate it online.
#include "conditional_model.hpp"
#define main astra_primal_original_entry
#include "AstraPrimal.cpp"
#undef main
namespace astra_primal {
int testedRollout=0,improvementsRoll=0;
template<class Model>
Seq policyRoll(const Model&m,const Node&node,const Seq&hint,double keep,double rankBias,double noise,double end){
    Seq p=node.prefix;PairBudget B=node.budget;auto cp=node.chain;
    int last=node.last,s=node.s;
    vector<int> succ(n+1,-1),rank(n);
    int prior=n;for(int t=0;t<n;t++){succ[prior]=hint[t];prior=hint[t];rank[prior]=t;}
    for(int t=p.size();t<n;++t){
        if((t&15)==0&&sec()>end)return {};
        int crit=criticalLeft(B.active,t),pick=-1;
        double mx=-1e100;
        for(int j=0;j<n;++j)if(B.active[j]&&Lo[j]<=t&&Hi[j]<=crit&&!(preds[j]&B.active).any()){
            if(B.next(j)>capB||(cp&&cp->next(j)>capB))continue;
            L ar=actualArc(m,last,j,last==n?0:s-c.O[last],t-1),sl=m.slotActual(j,t,s);
            if(ar==astra_inc::FORBIDDEN||sl==astra_inc::FORBIDDEN)continue;
            // Root/residual dual prices represent global use of destination
            // arc column and job row. They are fixed for an O(m²) rollout,
            // rather than updated greedily at each future commitment.
            double val=(ar+sl-node.a.v[j]-node.d.u[j])/double(T);
            if(succ[last]==j)val+=keep/n;
            val-=rankBias*rank[j]/(double(n)*n);
            if(m.mu>M){
                double damage=(cp?cp->next(j)-cp->lower():B.next(j)-B.lower);
                val-=.06*damage/max(1.,double(capB-(cp?cp->lower():B.lower)));
            }
            val+=noise*(unit()-.5)/n;
            if(val>mx){mx=val;pick=j;}
        }
        if(pick<0)return {};
        p.push_back(pick);B.take(pick);if(cp&&!cp->take(pick))return {};
        s+=c.O[pick];last=pick;
    }
    return p;
}
template<class Model>
void sweep(const Model&m,double end,int mode){
    if(bestPath.empty())return;
    Node x;x.a=m.arcInit;x.d=m.slotInit;if(chainModel)x.chain.emplace(*chainModel);
    int rebuilt=0;
    while((int)x.prefix.size()<n&&sec()<end-.03){
        int t=x.prefix.size();
        // Recondition on known prefix at geometrically separated depths if
        // the user requests it; actual board has no speculative branches.
        int stage=t==n/4?1:t==n/2?2:t==3*n/4?4:0;
        if(mode>=2&&stage&&!(rebuilt&stage)&&t>0&&sec()<end-.15){
            rebuilt|=stage;L old=x.bound();
            auto ret=rebuildConditional(m,x.a,x.d,x.budget.active,t,x.s,x.last,end-.10);
            if(ret==RebuildResult::impossible)break;
            if(ret==RebuildResult::success){rebuildCount++;rebuildReduction+=(old-x.bound())/double(T);}
        }
        auto at=x.a.reverse(x.last),dt=x.d.forward(t);
        int crit=criticalLeft(x.budget.active,t);
        vector<Choice> list;
        for(int j=0;j<n;++j)if(x.budget.active[j]&&Lo[j]<=t&&Hi[j]<=crit&&!(preds[j]&x.budget.active).any()){
            if(x.budget.next(j)>capB||(x.chain&&x.chain->next(j)>capB))continue;
            L ar=actualArc(m,x.last,j,x.last==n?0:x.s-c.O[x.last],t-1),sl=m.slotActual(j,t,x.s);
            if(ar==astra_inc::FORBIDDEN||sl==astra_inc::FORBIDDEN)continue;
            L pa=x.a.penalty(x.last,j,at),pd=x.d.penalty(j,t,dt);
            if(pa>=astra_inc::INF||pd>=astra_inc::INF)continue;
            L loss=x.a.weight(x.last,j)-ar+x.d.weight(j,t)-sl+pa+pd;
            list.push_back({j,ar,sl,loss,-loss/double(T)});
        }
        sort(list.begin(),list.end(),[](auto a,auto b){return a.loss<b.loss||(a.loss==b.loss&&a.j<b.j);});
        if(list.empty())break;
        auto incumbent=find_if(list.begin(),list.end(),[&](auto&q){return q.j==bestPath[t];});
        if(incumbent==list.end())break;
        L oldLoss=incumbent->loss;
        // Exact conditional upper-bound regret chooses promising deviations;
        // actual complete-route score, not this regret, decides acceptance.
        for(int k=0;k<min<int>(3,list.size())&&sec()<end-.03;++k){
            Choice q=list[k];if(q.j==bestPath[t])continue;
            if(q.loss>oldLoss+(L)(T*.4/max(1,n))&&k>0)break;
            Node child=x;if(!take(child,q,at,dt))continue;
            Seq old=bestPath;
            // Two deterministic retention strengths: primarily preserve
            // incumbent fragments, but allow globally ranked dual changes.
            double before=bestScore;
            for(double keep:{1.0,2.2})if(sec()<end-.025){
                auto p=policyRoll(m,child,old,keep,.65,0,end-.02);
                ++testedRollout;
                if(!p.empty())submit(p);
            }
            if(bestScore>before+1e-12){improvementsRoll++;break;}
        }
        auto chosen=find_if(list.begin(),list.end(),[&](auto&q){return q.j==bestPath[t];});
        if(chosen==list.end()||!take(x,*chosen,at,dt))break;
        exactNodes++;
    }
}
int runRoll(int argc,char**argv){
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    if(argc>2)limit=min(4.04,max(.1,atof(argv[2])));
    if(argc>3)rngState=strtoull(argv[3],nullptr,10);if(!rngState)rngState=1;
    int mode=argc>5?atoi(argv[5]):0;
    initPairCost();
    if(argc>4&&string(argv[4])!="-"){
        ifstream f(argv[4]);Seq p(n);bool ok=true;
        for(int&j:p){if(!(f>>j)||j<1||j>n){ok=false;break;}--j;}
        if(ok)submit(p);
    }
    if(bestPath.empty())bootstrap(min(.22,limit*.16));
    double startScore=bestScore;
    if(n>1&&edges>n/2&&sec()<limit-.18){
        try{auto cm=make_unique<chainpair::Model>();cm->build();if(cm->chains.size()<=32)chainModel=move(cm);}
        catch(...){}
    }
    if(n>1&&!bestPath.empty()&&sec()<limit-.1){
        L mu=(double(capB-bestSol.bill)*invB<.012?8*M:M);
        auto doSolve=[&](auto&m){
            if(!m.build(bestPath,mu,min(.8,limit*.32),7))return;
            rootUpper=m.ubScore(m.rootTop);
            sweep(m,limit-.025,mode);
        };
        try{
            if(mode&1){RankJointModel m;doSolve(m);}
            else{JointModel m;doSolve(m);}
        }catch(const exception&e){cerr<<"roll model failed: "<<e.what()<<"\n";}
    }
    if(bestPath.empty()&&sec()<limit-.01)bootstrap(limit-.01);
    if(!bestPath.empty())for(int i=0;i<n;++i)cout<<bestPath[i]+1<<(i+1==n?'\n':' ');
    cerr<<setprecision(13)<<"rollout start="<<startScore<<" final="<<bestScore<<" rootUB="<<rootUpper
        <<" tested="<<testedRollout<<" accept="<<improvementsRoll<<" prefixes="<<exactNodes
        <<" rebuilds="<<rebuildCount<<" sec="<<sec()<<"\n";
    return bestPath.empty()?3:0;
}
}
int main(int argc,char**argv){try{return astra_primal::runRoll(argc,argv);}catch(const exception&e){cerr<<e.what()<<'\n';return 2;}}
