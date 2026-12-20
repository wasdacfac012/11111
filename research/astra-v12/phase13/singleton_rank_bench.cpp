#include "singleton_rank.hpp"
#include "../phase12/primal_model.hpp"
#include "../phase12/chain_regret_sym.hpp"
#include "../phase12/chain_regret_rank.hpp"
#include <sys/resource.h>
using namespace astra_singleton_rank;
using std::cout;
using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
    if(argc<4)return 2;
    int n=atoi(argv[1]),bins=atoi(argv[2]),mode=atoi(argv[3]);
    std::mt19937_64 rng(argc>4?strtoull(argv[4],nullptr,10):15076213);
    std::vector<Job>a(n);
    for(int i=0;i<n;++i)a[i]={I64(rng()%50001),I64(1+rng()%10000)};
    auto groups=rank_bins(n,bins); Model fast;
    auto t=Clock::now();
    auto sec=[&](){return std::chrono::duration<double>(Clock::now()-t).count();};
    double st=0,gen=0,init=0,verify=0;
    std::uint64_t hash=0;
    if(mode!=1){
        if(!fast.build(a,groups))return 3;
        st=sec();
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j)for(int g=0;g<(int)groups.size();++g)
            hash=hash*1315423911u+fast.cost(i,j,g);
    }
    std::uint64_t rawhash=hash; hash=0;
    if(mode!=0){
        t=Clock::now();
        routing::n=n;routing::edges=0;
        for(int i=0;i<n;++i){
             routing::job[i]={a[i].o,a[i].p};routing::Lo[i]=0;routing::Hi[i]=n-1;routing::topo.push_back(i);
        }
        astra_primal::initPairCost();
        chainpair::Model cm;cm.build();chainpair::SymmetricRegretArcModel r(cm);
        chainpair::RegretRankModel rr(r);
        init=sec();
        // A monotone cursor traverses each generic envelope only once.
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j){
            auto h=rr.arc(i,j);int pos=h.low,k=0;I64 v=h.base;
            for(int g=0;g<(int)groups.size();++g){
                int target=std::clamp(h.bottom,groups[g].l,groups[g].h);
                while(k<(int)h.segments.size()&&pos+h.segments[k].len<=target){
                    const auto e=h.segments[k++];v+=e.rise;pos+=e.len;
                }
                // singleton all segments len=1 => no fractional term.
                assert(pos==target);
                if(mode==2&&v!=fast.cost(i,j,g))throw std::logic_error("benchmark mismatch");
                hash=hash*1315423911u+v;
            }
        }
        gen=sec()-init;
        if(mode==2&&hash!=rawhash)throw std::logic_error("hash mismatch");
    }
    rusage u{};getrusage(RUSAGE_SELF,&u);
    cout<<n<<","<<bins<<","<<groups.size()<<","<<mode<<","<<st<<","<<init<<","<<gen<<","<<u.ru_maxrss<<","<<(mode==0?rawhash:hash)<<"\n";
}
