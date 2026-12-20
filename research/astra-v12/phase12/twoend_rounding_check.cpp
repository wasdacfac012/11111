#include "twoend_monotone_model.hpp"
using namespace routing;
int main(){
    AstraTextReader in;if(!in.load()||!in.finish())return 2;
    astra_primal::MonotoneJointModel m;
    Seq route{1,2,3,0,4,5,6,7,8,9};
    if(eval(route).bill>capB||!m.build(route,M,1.0,0,1))return 3;
    int a=2,b=3,s=22;
    auto root=(*m.arcMatrix)(a,b);
    auto raw=m.JointModel::arcActual(a,b,s);
    auto fixed=m.arcActual(a,b,s);
    auto &edge=graph.edge[graph.key[a][b]];
    cout<<"m="<<edge.m<<" root="<<root<<" raw="<<raw<<" capped="<<fixed<<" val_m="<<edge.val(edge.m)<<" val_s="<<edge.val(s)<<'\n';
    if(raw<=root||fixed!=root)return 4;
}
