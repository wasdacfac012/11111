#include "singleton_rank.hpp"
#include "../phase12/primal_model.hpp"
#include "../phase12/chain_regret_sym.hpp"
#include "../phase12/chain_regret_rank.hpp"
using namespace astra_singleton_rank;
using std::cout;
void init_jobs(const std::vector<Job>&a){
    routing::n=a.size();routing::edges=0;
    routing::topo.clear();
    for(int i=0;i<routing::n;++i){
        routing::job[i]={a[i].o,a[i].p};routing::Lo[i]=0;routing::Hi[i]=routing::n-1;
        routing::preds[i].reset();routing::succs[i].reset();routing::pre[i].clear();routing::post[i].clear();
        routing::topo.push_back(i);
    }
    routing::fixedBill=0;
    astra_primal::initPairCost();
}
std::uint64_t rankChecks=0,intervalChecks=0,routeChecks=0,permChecks=0;
void verify(const std::vector<Job>&a,bool routes,bool exhaustive){
    int n=a.size();
    init_jobs(a);
    chainpair::Model cm;cm.build();
    if((int)cm.chains.size()!=n)throw std::logic_error("not singleton");
    chainpair::SymmetricRegretArcModel r(cm);
    chainpair::RegretRankModel rr(r);
    std::vector<Group> groups;
    for(int t=0;t<n-1;++t)groups.push_back({t,t});
    Model fast; if(!fast.build(a,groups))throw std::logic_error("allocation");
    if(fast.pair_min()!=cm.initialRemaining)throw std::logic_error("base bill mismatch");
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)if(i!=j){
        auto h=rr.arc(i,j);
        if(i==n||j==n){
            if(fast.cost(i,j,0)!=r.cost(i,j))throw std::logic_error("dummy");
            ++rankChecks;continue;
        }
        for(int t=0;t<n-1;++t){
            if(fast.cost(i,j,t)!=h.at(t))throw std::logic_error("hull exact rank");
            ++rankChecks;
        }
        if(exhaustive){
           for(int t=0;t<n-1;++t){
             I64 best=std::numeric_limits<I64>::max();
             std::vector<int> third;for(int k=0;k<n;++k)if(k!=i&&k!=j)third.push_back(k);
             for(int m=0;m<(1<<(n-2));++m)if(__builtin_popcount((unsigned)m)==t){
                 I64 v=r.regret[i][j][0]+r.regret[j][i][1];
                 for(int k=0;k<n-2;++k){
                     int b=third[k],q=(m>>k)&1;v+=r.regret[i][b][q]+r.regret[j][b][q];
                 }
                 best=std::min(best,v);
             }
             if(best!=fast.cost(i,j,t))throw std::logic_error("subset exact rank");
             ++permChecks;
           }
        }
    }
    std::vector<Group> g2=rank_bins(n,7);
    Model f2;if(!f2.build(a,g2))throw std::logic_error("allocation");
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j){
        auto h=rr.arc(i,j);
        for(int m=0;m<(int)g2.size();++m){
            if(f2.cost(i,j,m)!=h.interval(g2[m].l,g2[m].h))throw std::logic_error("hull interval");
            ++intervalChecks;
        }
    }
    if(routes){
        std::vector<int> p(n);std::iota(p.begin(),p.end(),0);
        do{
            I64 c=0,o=0;
            for(int i:p){c+=o*a[i].p;o+=a[i].o;}
            I64 lb=fast.start(p.front())+fast.end(p.back());
            for(int t=0;t<n-1;++t)lb+=fast.cost(p[t],p[t+1],t);
            if(lb>4*(c-fast.pair_min()))throw std::logic_error("route bound");
            ++routeChecks;
        }while(std::next_permutation(p.begin(),p.end()));
    }
}
int main(int argc,char**argv){
    std::mt19937_64 rng(10485878);
    int count=argc>1?std::atoi(argv[1]):100;
    auto start=std::chrono::steady_clock::now();
    for(int z=0;z<count;++z){
        int n=2+rng()%7,mode=z%8;
        std::vector<Job>a;
        for(int i=0;i<n;++i){
            I64 o,p;
            switch(mode){
                case 0:o=0;p=1+rng()%10000;break;
                case 1:o=123;p=456;break;
                case 2:o=rng()%5;p=1+rng()%5;break;
                case 3:p=1+rng()%499;o=10*p;break;
                case 4:p=1+rng()%300;o=20*p+100;break;
                case 5:o=rng()%50001;p=5200;break;
                case 6:o=(rng()%2)*50000;p=(rng()%2)?10000:1;break;
                default:o=rng()%50001;p=1+rng()%10000;break;
            }
            a.push_back({o,p});
        }
        verify(a,true,true);
    }
    // Medium randomized cross-points, duplicates, same ratios.
    for(int z=0;z<20;z++){
        int n=20+rng()%21;std::vector<Job>a;
        for(int i=0;i<n;++i){
            I64 p=1+rng()%5000,o=z%2?rng()%50001:p*5+(z%5)*10;
            a.push_back({o,p});
        }
        verify(a,false,false);
    }
    double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    cout<<"PASS cases="<<count+20<<" rank_checks="<<rankChecks<<" interval_checks="<<intervalChecks
        <<" subset_checks="<<permChecks<<" route_checks="<<routeChecks<<" seconds="<<sec<<"\n";
}
