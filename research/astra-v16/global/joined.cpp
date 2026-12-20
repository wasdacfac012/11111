// Standalone single-thread experiment. Depends only on the current input.
#define PROJECT_CORE
#define NETWORK_CORE
#include "cold.cpp"
#include "network.cpp"
int main(int argc,char**argv){
 AstraTextReader in;
 if(!in.load()||!in.finish())return 2;
 double until=argc>1?min(4.,atof(argv[1])):3.90;
 auto guide=make_unique<Guide>();guide->fit();
 Seq p;double best=-1;
 for(double mu:{.25,.70,1.50,3.,12.,100.,10000.})for(double b:{.40,1.}){
    auto q=guide->extract(mu,b);double z=activation::points(q);
    if(z>best){p=q;best=z;}
 }
 if(p.empty())return 3;
 guide.reset();Seq answer=p;double initial=best;
 long long nodes=0,repairs=0;int graphs=0,updates=0;
 if(n>=2&&sec()<until-.05){
    auto s=make_unique<Population>();
    if(argc>2)s->g.seed(strtoul(argv[2],nullptr,10));
    s->joint=s->charged=s->dynamic=s->defects=true;
    answer=s->improve(p,until-.04);
    nodes=s->calls;repairs=s->repairs;graphs=s->solves;updates=s->wins;
 }
 if(eval(answer).bill>capB)return 4;
 for(int x:answer)cout<<x+1<<" ";
 cout<<"\n";
 cerr<<setprecision(14)<<initial<<" "<<activation::points(answer)<<" "<<graphs<<" "<<nodes<<" "<<updates<<" "<<sec()<<" "<<repairs<<"\n";
}
