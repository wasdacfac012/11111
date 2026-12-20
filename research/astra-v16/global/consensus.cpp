#include "reader.hpp"
#include "consensus.hpp"
using namespace routing;
double points(const Seq&p){
 auto a=eval(p);if(a.bill>capB)return -1;
 return 100.*(Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.bill*invB-a.arcs.risk/500000.);
}
int main(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 auto w=make_unique<consensus::Envelope>();
 ifstream f(argv[1]);
 vector<Seq> bag;Seq p(n);
 while(true){
   for(auto&i:p){if(!(f>>i))goto done;--i;}
   if(eval(p).bill<=capB&&find(bag.begin(),bag.end(),p)==bag.end())bag.push_back(p);
 }
 done:
 if(bag.empty())return 3;
 sort(bag.begin(),bag.end(),[](const Seq&x,const Seq&y){return points(x)>points(y);});
 p=bag[0];double start=points(p);double until=sec()+(argc>2?atof(argv[2]):.7);int pairs=0,improved=0;
 long long states=0,records=0;
 for(int i=1;i<int(bag.size())&&sec()<until;i++){
   auto q=w->solve(p,bag[i],Q+eval(p).arcs.gain,1.,until);
   if(!q.empty()){
      pairs++;states+=w->ideals;records+=w->amount;
      if(points(q)>points(p)+1.e-10){p=q;improved++;}
   }
 }
 cerr<<setprecision(14)<<argv[1]<<" "<<bag.size()<<" "<<pairs<<" "<<states<<" "<<records<<" "<<improved<<" "<<start<<" "<<points(p)<<" "<<points(p)-start<<" "<<sec()<<"\n";
 for(int x:p)cout<<x+1<<" ";
}
