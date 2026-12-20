// Independent test harness. A parent must be generated inside a full timed solver.
#include "../tight/common.hpp"
#include "chart.hpp"
int main(int argc,char**argv){
    using namespace routing;
    if(argc<3)return 2;
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    ifstream f(argv[1]);Seq p(n);
    for(int& x:p){if(!(f>>x))return 3;--x;}
    auto t=make_unique<restore::Chart>(argc>3?stoull(argv[3]):15076213);
    t->run(p,stod(argv[2]),argc>4?stoi(argv[4]):-1);
    for(int u:t->p)cout<<u+1<<' ';
    cout<<'\n';
    cerr<<setprecision(8)<<sec()<<','<<t->charts<<','<<t->expansions<<','<<t->composed<<','<<t->alternative<<','<<t->saved<<','<<t->changes<<','<<t->maxKept<<','<<t->totalMoves<<','<<t->combinations<<','<<t->packingGain<<','<<t->packedActions<<"\n";
}
