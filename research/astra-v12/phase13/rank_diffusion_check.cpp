#include "singleton_rank_joint.hpp"
int main(int argc,char**argv){
    using namespace astra_rank_diffusion;
    std::mt19937_64 rng(8348726);
    int cases=argc>1?atoi(argv[1]):128;long long checks=0,paths=0,feasible=0,monotone=0;
    for(int z=0;z<cases;++z){
        n=2+rng()%7;edges=0;Q=rng()%100000;fixedBill=1+rng()%100000;
        capB=fixedBill;topo.clear();
        I64 O=0,P=0;
        for(int i=0;i<n;++i){
            job[i]={I64(rng()%50001),I64(1+rng()%10000)};
            if(z%5==0) job[i].tok=0;
            if(z%5==1) job[i].fee=1000;
            O+=job[i].tok;P+=job[i].fee;
            Lo[i]=0;Hi[i]=n-1;preds[i].reset();succs[i].reset();pre[i].clear();post[i].clear();topo.push_back(i);
            arc[n][i]=arc[i][n]={0,0};
        }
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)arc[i][j]={int(rng()%100001),int(rng()%1001)};
        capB+=max<I64>(1,O*P*(3+z%5)/10);invB=1./capB;
        Seq p(n);iota(p.begin(),p.end(),0);
        for(L mu:{M,14*M}){
            Joint m;if(!m.build(p,mu,1+z%9))throw logic_error("model build");
            vector<L> before;
            do{before.push_back(m.routeMode(p));}while(next_permutation(p.begin(),p.end()));
            paths+=before.size();
            for(int sweep=1;sweep<=6;++sweep){
                m.iterate(sweep,1e9,z%3);
                if(m.sweeps!=sweep||m.history.back()>m.history[m.history.size()-2])throw logic_error("nonmonotone sweep");
                ++monotone;
                size_t k=0;
                do{
                    Sol s=eval(p);
                    L v=m.routeMode(p);
                    if(v!=before[k++])throw logic_error("reparameterization changed route");
                    if(v>m.lastTop)throw logic_error("matching bound invalid");
                    Z lhs=Z(v+m.constant)*m.H*capB;
                    Z rhs=Z(T)*s.arcs.gain*capB-Z(T/500000)*s.arcs.risk*m.H*capB-Z(T/M)*mu*s.bill*m.H+Z(T/M)*(mu-M)*m.H*capB;
                    if(lhs<rhs)throw logic_error("tangent upper invalid");
                    if(s.bill<=capB)++feasible;
                    ++checks;
                }while(next_permutation(p.begin(),p.end()));
            }
        }
    }
    std::cout<<"PASS cases="<<cases<<" multipliers=2 permutation_runs="<<paths<<" checks="<<checks<<" feasible_checks="<<feasible<<" monotone_sweeps="<<monotone<<" sec="<<sec()<<"\n";
}
