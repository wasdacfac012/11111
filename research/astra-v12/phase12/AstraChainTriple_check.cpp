#include "primal_model.hpp"
#include "chain_triple_budget.hpp"
using namespace routing;
int main(int argc,char**argv){
 try{
    AstraTextReader in;if(!in.load()||!in.finish())return 2;
    chainpair::Model m;m.build();chainpair::TripleModel tr(m);
    long long routes=0,prefixes=0,strong=0,maxextra=0;long double total=0;
    auto check=[&](Seq p){
        Sol z=eval(p);if(z.bill>capB)return;
        ++routes;chainpair::Prefix cp(m);
        for(int j:p){
            I64 a=tr.correction(cp.progress);if(a>=routing::INF||cp.lower()+a>z.bill)throw runtime_error("triple upper bill");
            ++prefixes;strong+=a>0;maxextra=max(maxextra,a);total+=(long double)a/capB;
            if(!cp.take(j))throw runtime_error("lost chain prefix");
        }
        if(tr.correction(cp.progress)!=0)throw runtime_error("terminal correction");
    };
    if(argc>=2){ifstream f(argv[1]);Seq p(n);for(int &j:p){f>>j;--j;}check(p);}
    else if(n<=9){Seq p(n);iota(p.begin(),p.end(),0);do{check(p);}while(next_permutation(p.begin(),p.end()));}
    else return 2;
    cout<<n<<","<<m.chains.size()<<","<<tr.considered<<","<<tr.positive<<","<<tr.chosen.size()<<","<<tr.initialCorrection<<","<<routes<<","<<prefixes<<","<<strong<<","<<maxextra<<","<<setprecision(12)<<(prefixes?total/prefixes:0)<<","<<sec()<<"\n";
    return routes?0:3;
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
