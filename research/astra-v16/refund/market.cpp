#include "solve.hpp"
using namespace routing;
using namespace routing::recover;
struct Market{
 Dual d;
 int reached=0,paths=0,good=0,work=0;
 double best=-1,initial=0,upper=100,end;
 Seq ans;
 vector<Seq> hist;
 bool run(double h,double prior){
    d.build(h,1.);
    auto p=make_unique<Node>();
    if(!p->init(d))return false;
    upper=min(upper,100*h/max(1,Q+100000*(n-1))*exp((Q-h)/h-p->optimistic(d)/10000));
    Seq perm;
    ++paths;
    for(int k=0;k<n;k++){
       if(sec()>end)return false;
       auto a=p->scan(d,k);
       ++work;
       if(a.empty())return false;
       // Estimate the opportunity cost of money by a logarithmic
       // barrier on the remaining slack after reserving the projected bill.
       double slack=unit*capB-p->s.bound;
       double future=prior*(n-k-1);
       for(auto &m:a){
          m.score=m.increase;
          if(slack>0&&future>0)m.score-=future*log1p(-min(.999999999,double(m.step)/slack));
          // Estimate how many legal exits would remain after choosing i.
          int i=m.i;
          if(k+1<n){
             double runner=Big;int fan=0;
             auto seen=p->s.seen;seen.set(i);
             for(auto v:p->s.rem)if(v!=i&&Lo[v]<=k+1&&Hi[v]>k&&!(preds[v]&~seen).any()){
                double e=p->a.slack(i,v);
                if(e>=Big/2)continue;
                ++fan;runner=min(runner,e);
             }
             m.score+=runner;
          }
       }
       auto z=*min_element(a.begin(),a.end(),[](auto &x,auto &y){return x.score<y.score;});
       if(z.score>=Big/2)return false;
       p->extend(d,k,z);perm.push_back(z.i);reached=max(reached,k+1);
    }
    auto s=eval(perm);assert(s.bill*unit==p->s.bound&&s.bill<=capB);
    double val=100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-s.bill*invB-s.arcs.risk/500000.);
    if(!good++)initial=val;
    if(val>best){ans=perm;best=val;}
    hist.push_back(perm);
    return true;
 }
 void solve(double budget,int tries){
    end=budget;d.f.init();
    double h=max(1.,Q+60000.*(n-1));
    double needed=1.*d.f.root/(unit*capB);
    double price=min(1.,1.-needed);
    for(int it=0;it<tries&&sec()<end-.01;it++){
       double b=0;
       if(it!=1&&price>0)b=(1./(1+price*n))*(1000./n);
       if(it==2)b=1000./n;
       if(it==3)b=100./n;
       run(h,b);
       if(!ans.empty())h=max(1.,Q+double(eval(ans).arcs.gain));
    }
 }
};
int main(int argc,char**argv){
 AstraTextReader f;if(!f.load()||!f.finish())return 2;
 auto s=make_unique<Market>();
 s->solve(argc>1?atof(argv[1]):3.91,argc>2?atoi(argv[2]):4);
 for(int i:s->ans)cout<<i+1<<" ";cout<<"\n";
 cerr<<setprecision(13)<<s->work<<" "<<s->reached<<" "<<s->good<<" "<<s->initial<<" "<<s->best<<" "<<s->upper<<" "<<sec()<<" "<<1.*s->d.f.root/unit/capB<<"\n";
 return s->ans.empty()?1:0;
}
