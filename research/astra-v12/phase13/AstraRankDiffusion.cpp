#include "singleton_rank_joint.hpp"
int main(int argc,char**argv){
    using namespace astra_rank_diffusion;
    AstraTextReader rd;if(!rd.load()||!rd.finish()||argc<2)return 2;
    Seq p(n);ifstream f(argv[1]);for(int&i:p){if(!(f>>i)||i<1||i>n)return 2;--i;}
    Sol sol=eval(p);if(sol.bill>capB)return 3;
    double end=argc>2?atof(argv[2]):2.4;
    L mul=argc>3?atoll(argv[3]):M;int bins=argc>4?atoi(argv[4]):24;
    Joint m;if(!m.build(p,mul,bins))return 4;
    m.iterate(100,end,argc>5?atoi(argv[5]):1);
    std::cout<<setprecision(13)<<n<<","<<m.G<<","<<m.sweeps<<","<<score(sol)<<","<<m.scoreUB(m.rootTop)<<","<<m.scoreUB(m.lastTop)<<","<<m.generated<<","<<sec()<<"\n";
    for(L a:m.history)std::cerr<<a<<" ";
    std::cerr<<"\n";
}
