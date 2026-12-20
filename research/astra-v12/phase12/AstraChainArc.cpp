// Pair-projection reduced fees as a cost-aware arc assignment relaxation.
#include "primal_model.hpp"
#define main old_chainpair_entry
#include "AstraChainPair.cpp"
#undef main
#include "chain_regret_arc.hpp"
namespace chainarc {
using namespace solver;
using namespace chainpair;
struct ArcSearch{
 const Model&m; const RegretArcModel &fee;
 Search cheap;
 long long H,mu=M,T0;
 Assignment root;
 long done=0,failed=0,steps=0;
 ArcSearch(const Model&model,const RegretArcModel&f):m(model),fee(f),cheap(model){
    T0=Prefix(m).lower();H=max<I64>(1,Q+85000LL*(n-1));
    if(T0*100>=capB*98)mu=10*M;else if(T0*100>=capB*93)mu=3*M;
    build(mu);
 }
 I64 reward(int i,int j,I64 billRegret)const{
    return upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk
      -downward(Z(T/M)*mu*billRegret,2*capB);
 }
 void build(I64 eta){
    mu=eta;
    auto w=make_shared<Matrix>(n+1);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(fee.cost(i,j)<routing::INF)
     (*w)(i,j)=reward(i,j,fee.cost(i,j));
    if(!root.solve(w))throw runtime_error("chain-regret assignment infeasible");
 }
 double upper()const{
    I64 val=root.score+(T/M)*(mu-M)-downward(Z(T/M)*mu*T0,capB);
    return double(exact::ub(H,val))/T;
 }
 bool rollout(int policy){
    Prefix cb(m);Assignment A=root;
    bitset<Max> seen,active;for(int i=0;i<n;i++)active[i]=1;
    Seq path;int last=n;I64 lastRegret=0;
    for(int t=0;t<n;t++){
        if(sec()>timeLimit-.06)return false;++steps;
        int critical=criticalLeft(active,t);auto tree=A.reverse(last);
        int bestj=-1;I64 bestRegret=0;double bestkey=1e300;
        for(int a=0;a<(int)m.chains.size();a++){
            int q=cb.progress[a];if(q==(int)m.chains[a].size())continue;
            int j=m.chains[a][q];
            if(Lo[j]>t||Hi[j]<t||Hi[j]>critical||(preds[j]&~seen).any())continue;
            I64 next=cb.next(j);if(next>capB)continue;
            I64 r=fee.actualTask(j,cb.progress);
            if(r>=routing::INF||r!=next-cb.lower())throw runtime_error("transition fee identity mismatch");
            I64 w=(*A.matrix)(last,j);
            if(w==astra_inc::FORBIDDEN)continue;
            auto loss=A.penalty(last,j,tree);if(loss>=astra_inc::INF)continue;
            I64 actual=reward(last,j,lastRegret+r);
            if(actual>w)throw runtime_error("cost-conditioned edge exceeds relaxation");
            double key=loss+w-actual;
            // If enabled, charge a future half of j's revealed regret too;
            // this is ranking only (not a new bound).
            if(policy%3==1)key+=double(T)*mu/M*r/(2.*capB);
            if(policy%3==2)key+=double(T)*mu/M*r/capB;
            if(policy>=3)key+=T*(.00025+.00010*(policy%5))*(-log(uniform()));
            if(key<bestkey){bestkey=key;bestRegret=r;bestj=j;}
        }
        if(bestj<0){++failed;return false;}
        if(!A.force(last,bestj,tree)||!cb.take(bestj))throw runtime_error("chain arc update");
        path.push_back(bestj);seen[bestj]=1;active[bestj]=0;last=bestj;lastRegret=bestRegret;
    }
    if(fee.cost(last,n)>lastRegret||eval(path).bill!=cb.lower())throw runtime_error("closing fee identity");
    ++done;offer(move(path));return true;
 }
};
}
int main(int argc,char **argv){
 using namespace solver;using namespace chainarc;
 if(argc>1)timeLimit=min(4.05,max(.15,atof(argv[1])));
 if(argc>2)rndState=stoull(argv[2])|1;
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(n<=9){Seq p(n);iota(p.begin(),p.end(),0);do{offer(p);}while(next_permutation(p.begin(),p.end()));}
 else try{
    Model m;m.build();RegretArcModel fee(m);ArcSearch s(m,fee);
    double ub=s.upper();s.cheap.costConstruct(12);
    for(int q=0;q<100&&sec()<timeLimit-.09;q++){
        if(q==35&&s.mu!=M)s.build(max<I64>(M,s.mu/2));
        s.rollout(q);
    }
    cerr<<"CHAINARC chains="<<m.chains.size()<<" root_bill="<<s.T0<<" ub="<<setprecision(12)<<ub
        <<" completed="<<s.done<<" failed="<<s.failed<<" steps="<<s.steps<<" ";
 }catch(const exception&e){cerr<<"MODEL_FAILURE "<<e.what()<<" ";}
 cerr<<"best="<<(best.empty()?0:astra_primal::score(bestSol))<<" elapsed="<<sec()<<"\n";
 if(best.empty())return 3;
 for(int i=0;i<n;i++)cout<<best[i]+1<<(i==n-1?'\n':' ');
}
