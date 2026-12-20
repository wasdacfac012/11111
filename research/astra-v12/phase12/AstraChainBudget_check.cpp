#include "primal_model.hpp"
#include "chain_pair_budget.hpp"
using namespace routing;
using namespace astra_primal;
int main(int argc,char**argv){
    try{
        AstraTextReader in;if(!in.load()||!in.finish())return 2;
        chainpair::Model m;m.build();initPairCost();
        long long states=0,strict=0,prunes=0,perm=0;
        long long maxExtra=0;long double sumExtra=0;
        auto visit=[&](const Seq &p,bool exhaust){
            Sol z=eval(p);if(z.bill>capB)return;
            ++perm;chainpair::Prefix cp(m);PairBudget simple;
            for(int j:p){
                I64 a=cp.lower(),b=simple.lower;
                if(a<b||a>z.bill)throw runtime_error("projection bound violation");
                ++states;strict+=a>b;maxExtra=max(maxExtra,a-b);sumExtra+=(long double)(a-b)/capB;
                if(exhaust)for(int k=0;k<n;k++)if(simple.active[k]&&cp.progress[m.lane[k]]==m.offset[k]){
                    if(cp.next(k)>capB&&simple.next(k)<=capB)++prunes;
                }
                I64 nx=cp.next(j);if(!cp.take(j)||cp.lower()!=nx)throw runtime_error("update mismatch");
                simple.take(j);
            }
            if(cp.lower()!=z.bill||simple.lower!=z.bill)throw runtime_error("terminal cost mismatch");
        };
        if(argc>=2){Seq p(n);ifstream f(argv[1]);for(int &v:p){f>>v;--v;}visit(p,false);}
        else if(n<=9){Seq p(n);iota(p.begin(),p.end(),0);do{visit(p,true);}while(next_permutation(p.begin(),p.end()));}
        else return 2;
        chainpair::Prefix cp(m);
        cout<<n<<","<<m.chains.size()<<","<<perm<<","<<states<<","<<strict<<","<<prunes<<","<<rootLower<<","<<cp.lower()<<","<<maxExtra<<","<<setprecision(13)<<(states?sumExtra/states:0)<<","<<sec()<<"\n";
        return perm?0:3;
    }catch(const exception&e){cerr<<e.what()<<"\n";return 1;}
}
