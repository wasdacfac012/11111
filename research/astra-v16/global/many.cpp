#include "reader.hpp"
#include "many.hpp"
using namespace routing;
double pt(const Seq&p){
 auto a=eval(p);if(a.bill>capB)return -1;
 return 100.*(Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.bill*invB-a.arcs.risk/500000.);
}
int main(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 auto s=make_unique<many::Multi>();if(!s->cover())return 3;
 ifstream f(argv[1]);Seq p(n);vector<Seq> bag;
 while(f>>p[0]){
   for(int i=1;i<n;i++)f>>p[i];for(int&i:p)--i;
   if(eval(p).bill<=capB&&find(bag.begin(),bag.end(),p)==bag.end())bag.push_back(p);
 }
 if(bag.empty())return 4;
 sort(bag.begin(),bag.end(),[](auto&x,auto&y){return pt(x)>pt(y);});
 p=bag[0];
 double initial=pt(p);s->deadline=sec()+(argc>2?atof(argv[2]):2.);
 int cap=argc>3?atoi(argv[3]):3000000;
 for(int h=bag.size();h>=2&&sec()<s->deadline;h=(h+1)/2){
    for(int span:{n,64,32,24,16,12,8}){
      if(sec()>=s->deadline)break;
      double start=sec();bool ok=s->build(bag,h,span,cap);
      if(!ok){cerr<<h<<" "<<span<<" skip "<<s->volume<<" "<<sec()-start<<"\n";continue;}
      auto a=s->solve(Q+eval(p).arcs.gain);
      if(a.empty())break;
      cerr<<h<<" "<<span<<" "<<s->count<<" "<<s->volume<<" "<<sec()-start<<" "<<pt(a)-initial<<"\n";
      if(pt(a)>pt(p))p=a;
      break;
    }
 }
 for(int x:p)cout<<x+1<<" ";
 cerr<<setprecision(14)<<argv[1]<<" "<<initial<<" "<<pt(p)<<" "<<pt(p)-initial<<" "<<sec()<<"\n";
}
