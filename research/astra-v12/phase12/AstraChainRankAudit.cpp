// Audit of chain-pair regret rank envelope against actual path regrets.
// Not a primal solver; consumes a validated same-instance witness file.
#include "primal_model.hpp"
#include "chain_regret_rank.hpp"
int main(int argc,char**argv){
    using namespace routing;using namespace chainpair;
    AstraTextReader rd;if(!rd.load()||!rd.finish()||argc<2)return 2;
    Seq p(n);ifstream f(argv[1]);for(int&j:p){if(!(f>>j)||j<1||j>n)return 2;--j;}
    auto sol=eval(p);if(sol.bill>capB)return 3;
    Model m;m.build();
    if(m.chains.size()>32){cout<<n<<","<<m.chains.size()<<",skip\n";return 0;}
    RegretArcModel e(m);RegretRankModel rank(e);
    vector<int> q(m.chains.size(),0);vector<I64> exactTask(n);
    I64 exactSum=0,slotMin=0,slotRank=0;
    for(int t=0;t<n;t++){
        int i=p[t];I64 r=e.actualTask(i,q);
        auto h=rank.slot(i);
        I64 s=h.at(t),v=h.interval(h.low,h.high);
        if(r>=INF||s>r||v>s)return 4;
        exactTask[t]=r;exactSum+=r;slotMin+=v;slotRank+=s;
        ++q[m.lane[i]];
    }
    if(exactSum!=sol.bill-m.initialRemaining-fixedBill)return 5;
    I64 arcBase=0,arcRank=0,arcRootRank=0,arcConditional=0;
    fill(q.begin(),q.end(),0);
    for(int t=-1;t<n;t++){
        int i=t<0?n:p[t],j=t+1==n?n:p[t+1];
        I64 exact=(t<0?0:exactTask[t])+(t+1==n?0:exactTask[t+1]);
        I64 base=e.cost(i,j);auto h=rank.arc(i,j);
        I64 at=h.at(t),v;
        if(t<0||t+1==n)v=at;
        else v=h.interval(max(Lo[i],Lo[j]-1),min(Hi[i],Hi[j]-1));
        auto hc=rank.arc(i,j,&q);I64 con=hc.at(t);
        if(base>v||v>at||at>con||con>exact){
            cerr<<"bad envelope "<<t<<" base="<<base<<" v="<<v<<" at="<<at<<" con="<<con<<" exact="<<exact<<"\n";return 6;
        }
        arcBase+=base;arcRootRank+=v;arcRank+=at;arcConditional+=con;
        if(t>=0)++q[m.lane[i]];
    }
    cout<<n<<","<<m.chains.size()<<","<<m.initialRemaining+fixedBill<<","<<sol.bill<<","<<exactSum<<","
        <<slotMin<<","<<slotRank<<","<<arcBase<<","<<arcRootRank<<","<<arcRank<<","<<arcConditional<<","<<2*exactSum<<","<<sec()<<"\n";
}
