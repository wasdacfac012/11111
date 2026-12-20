// Chain-pair fee decomposition + exact gain-risk arc assignment.
// Stand-alone C++17 research solver. No external route is needed.
#include "primal_model.hpp"
#include "chain_pair_budget.hpp"
using namespace routing;
using namespace astra_primal;
namespace solver {
using astra_inc::Matrix;using astra_inc::Assignment;
static double timeLimit=3.95;
static uint64_t rndState=15076213;
uint32_t rng(){rndState^=rndState<<13;rndState^=rndState>>7;rndState^=rndState<<17;return uint32_t(rndState);}
double uniform(){return (rng()+.5)/4294967296.;}
static Seq best;
static Sol bestSol;
double scoreLog(Sol z){
    if(z.bill>capB)return -1e300;
    if(Q+z.arcs.gain==0)return -1e299;
    return log(double(Q+z.arcs.gain))-double(z.bill)/capB-double(z.arcs.risk)/500000;
}
bool offer(Seq p){Sol z=eval(p);if(z.bill>capB)return false;if(best.empty()||scoreLog(z)>scoreLog(bestSol)){best=move(p);bestSol=z;return true;}return false;}
bool arcOK(int i,int j){
    if(i==j)return false;
    if(i==n)return Lo[j]==0&&preds[j].none();
    if(j==n)return Hi[i]==n-1&&succs[i].none();
    return !preds[i][j]&&!(succs[i]&preds[j]).any()&&max(Lo[i],Lo[j]-1)<=min(Hi[i],Hi[j]-1);
}
struct Search{
    const chainpair::Model &model;
    Assignment root;
    vector<vector<int>> after;
    I64 H;
    I64 rootBill;
    long long eta=M;
    long completed=0,failed=0,steps=0;
    Search(const chainpair::Model& m):model(m),rootBill(chainpair::Prefix(m).lower()){
        H=max<I64>(1,Q+85000LL*(n-1));
        auto a=make_shared<Matrix>(n+1);
        for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(arcOK(i,j))
            (*a)(i,j)=upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;
        if(!root.solve(a))throw runtime_error("no root assignment");
        if(rootBill*100>=capB*98)eta=10*M;
        else if(rootBill*100>=capB*93)eta=3*M;
    }
    I64 charge(I64 delta,I64 mu)const{return downward(Z(T/M)*mu*delta,capB);}
    double upper()const{
        I64 x=root.score-charge(rootBill,eta)+(T/M)*(eta-M);
        return exact::ub(H,x)/(double)T;
    }
    bool rollout(int policy){
        chainpair::Prefix cb(model);Assignment A=root;
        bitset<Max> active,seen;for(int i=0;i<n;i++)active[i]=1;
        Seq p;p.reserve(n);int last=n;
        const int k=model.chains.size();
        I64 mu=eta;
        if(policy%6==1)mu=max<I64>(M,eta/2);
        if(policy%6==2)mu=min<I64>(20*M,eta*2);
        for(int t=0;t<n;t++){
            if(sec()>timeLimit-.065)return false;
            ++steps;
            int critical=criticalLeft(active,t);
            auto tree=A.reverse(last);
            struct Item {int j;I64 val,bill,loss;double key;};
            vector<Item> choices;
            for(int a=0;a<k;a++){
                if(cb.progress[a]==(int)model.chains[a].size())continue;
                int j=model.chains[a][cb.progress[a]];
                if(Lo[j]>t||Hi[j]<t||Hi[j]>critical||(preds[j]&~seen).any())continue;
                I64 newBill=cb.next(j);if(newBill>capB)continue;
                I64 loss=A.penalty(last,j,tree);if(loss>=astra_inc::INF)continue;
                I64 fee=charge(newBill-cb.lower(),mu);
                if(fee<0)throw runtime_error("negative chain projection regret");
                double key=loss+fee;
                if(policy>=3)key+=T*(.00035+.00020*(policy%5))*(-log(uniform()));
                choices.push_back({j,fee,newBill,loss,key});
            }
            if(choices.empty()){++failed;return false;}
            // Cheap extra local continuation bound: use one reduced-cost arc
            // after the tentative forced j and restrict to potential next heads.
            if(policy%6>=4&&t+1<n){
                for(auto &x:choices){
                    int j=x.j;I64 bestNext=astra_inc::INF;
                    bitset<Max> avail=seen;avail[j]=1;
                    for(int a=0;a<k;a++){
                        int q=cb.progress[a]+(a==model.lane[j]);
                        if(q==(int)model.chains[a].size())continue;
                        int v=model.chains[a][q];
                        if(Lo[v]>t+1||Hi[v]<t+1||(preds[v]&~avail).any())continue;
                        I64 w=(*A.matrix)(j,v);
                        if(w==astra_inc::FORBIDDEN)continue;
                        bestNext=min(bestNext,A.u[j]+A.v[v]-w);
                    }
                    if(bestNext==astra_inc::INF){x.key=1e300;continue;}
                    x.key+=max<I64>(0,A.u[last]+A.v[j]-(*A.matrix)(last,j)+bestNext-x.loss);
                }
            }
            auto q=min_element(choices.begin(),choices.end(),[](auto &a,auto &b){return a.key<b.key;});
            if(q->key>=1e299){++failed;return false;}
            int j=q->j;
            if(!A.force(last,j,tree)||!cb.take(j))throw runtime_error("matching or fee update failed");
            p.push_back(j);seen[j]=1;active[j]=0;last=j;
        }
        if(eval(p).bill!=cb.lower())throw runtime_error("exact terminal bill mismatch");
        ++completed;offer(move(p));return true;
    }
    // Cost-only chain-cover regret constructor. Used before high-gain search
    // to protect feasibility on tight budgets, with true scoring of outcomes.
    void costConstruct(int trials){
        int k=model.chains.size();
        for(int policy=0;policy<trials&&sec()<min(.48,timeLimit-.1);policy++){
            chainpair::Prefix cb(model);bitset<Max> active,seen;
            for(int i=0;i<n;i++)active[i]=1;
            Seq p;int last=n;
            for(int t=0;t<n;t++){
                int crit=criticalLeft(active,t);double val=1e300;int chosen=-1;
                for(int a=0;a<k;a++)if(cb.progress[a]<(int)model.chains[a].size()){
                    int j=model.chains[a][cb.progress[a]];
                    if(Lo[j]>t||Hi[j]>crit||(preds[j]&~seen).any())continue;
                    I64 next=cb.next(j);if(next>capB)continue;
                    double key=(next-cb.lower())/(double)capB*n;
                    if(policy%3==1)key-=.08*(arc[last][j].gain/100000.-.2*arc[last][j].risk/1000.);
                    if(policy%3==2)key-=.20*(arc[last][j].gain/100000.-.2*arc[last][j].risk/1000.);
                    if(policy)key+=.01*uniform();
                    if(key<val){val=key;chosen=j;}
                }
                if(chosen<0)break;
                cb.take(chosen);p.push_back(chosen);active[chosen]=0;seen[chosen]=1;last=chosen;
            }
            if((int)p.size()==n)offer(move(p));
        }
    }
};
}
int main(int argc,char**argv){
    using namespace solver;
    if(argc>1)timeLimit=min(4.05,max(.15,atof(argv[1])));
    if(argc>2)rndState=stoull(argv[2])|1;
    AstraTextReader input;if(!input.load()||!input.finish())return 2;
    if(n<=9){
        Seq p(n);iota(p.begin(),p.end(),0);do{offer(p);}while(next_permutation(p.begin(),p.end()));
    }else try{
        chainpair::Model m;m.build();Search s(m);
        s.costConstruct(12);
        for(int q=0;q<80&&sec()<timeLimit-.09;q++)s.rollout(q);
        cerr<<"CHAINPAIR chains="<<m.chains.size()<<" root_bill="<<s.rootBill
            <<" ub="<<setprecision(12)<<s.upper()<<" completed="<<s.completed<<" failed="<<s.failed<<" steps="<<s.steps<<" ";
    }catch(const exception &e){cerr<<"MODEL_FAILURE: "<<e.what()<<" ";}
    cerr<<"best="<<(best.empty()?0:astra_primal::score(bestSol))<<" elapsed="<<sec()<<"\n";
    if(best.empty())return 3;
    for(int i=0;i<n;i++)cout<<best[i]+1<<(i==n-1?'\n':' ');
    return 0;
}
