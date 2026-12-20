#include "model.hpp"
#include "starter.hpp"
Model m;
int main(){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 m.init(true);Seq answer;double high=-1;
 for(bool rev:{false,true}){
    Seq p=cheapOrder(m,rev);if(p.empty())continue;
    auto s=eval(p);
    if(s.bill>capB)continue;
    double value=100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-double(s.bill)/capB-s.arcs.risk/500000.);
    if(value>high)answer=p,high=value;
 }
 cerr<<setprecision(14)<<high<<","<<sec()<<"\n";
 for(int x:answer)cout<<x+1<<" ";cout<<"\n";
 return answer.empty()?3:0;
}
