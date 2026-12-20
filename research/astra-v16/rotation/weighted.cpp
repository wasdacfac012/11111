#include "../tight/common.hpp"
#include "weighted.hpp"
int main(int argc,char**argv){
    using namespace routing;
    if(argc<4)return 2;
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    ifstream f(argv[1]);Seq p(n);
    for(int& x:p){if(!(f>>x))return 3;--x;}
    auto t=make_unique<weighted::Model>();
    t->solve(p,stod(argv[2]),stoi(argv[3]),argc>4&&stoi(argv[4]));
    for(int u:t->answer)cout<<u+1<<' ';
    cout<<'\n';
    cerr<<setprecision(8)<<sec()<<','<<t->chosen<<','<<t->estimate<<','<<t->nodes.size()<<','<<t->edges.size()<<','<<t->turns<<','<<t->passes<<','<<t->feasible<<','<<t->price<<"\n";
}
