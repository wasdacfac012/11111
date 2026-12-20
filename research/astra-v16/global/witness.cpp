#include "reader.hpp"
#include "section.hpp"
#include "activate.hpp"
using namespace routing;
struct Group:section::Search{
 using Mask=bitset<Max>;
 struct Field{double price;Mask cuts;int source,dest;};
 vector<Field> options;
 vector<int> useAt[Max];
 activation::Project project;
 void generate(double until){
   project.collect(best,until);options.clear();
   for(int i=0;i<=n;i++)useAt[i].clear();
   auto& pool=project.choices;
   sort(pool.begin(),pool.end(),[](const auto&a,const auto&b){return a.merit>b.merit;});
   for(auto&v:pool){
      Mask cuts;
      int prev=-1;
      for(int x:v.q){int cur=project.index[x];if(cur!=prev+1)cuts[prev+1]=1;prev=cur;}
      if(prev+1!=n)cuts[prev+1]=1;
      if(cuts.count()<3||cuts.count()>section::D+1)continue;
      int i=project.index[v.a]+1,j=project.index[v.b];
      useAt[i].push_back(options.size());useAt[j].push_back(options.size());
      options.push_back({v.merit,cuts,i,j});
   }
 }
 double trial(Seq&cuts,double multiplier){
    if(!prepare(best,cuts,multiplier))return 1e100;
    margin+=(multiplier-1)*H*((capB-sol.bill)*invB);
    return margin;
 }
 Seq run(Seq p,double until){
    best=p;sol=eval(p);high=value(sol);deadline=until;
    generate(until);
    while(sec()<until-.003&&options.size()){
       int K=min(n+1,27+int(gen()%35)),N=options.size();
       int start=gen()%min(N,3*n);
       int seed=(gen()%2?start:rounds%min(N,n));
       Mask picked;
       priority_queue<pair<double,int>> links;
       auto add=[&](int x){
         auto&v=options[x];
         auto z=v.cuts&~picked;
         if(picked.count()+z.count()>K)return false;
         picked|=z;
         for(int i=z._Find_first();i<=n;i=z._Find_next(i))for(int j:useAt[i]){
             const auto&a=options[j];
             size_t r=(a.cuts&~picked).count();
             if(r)links.push({a.price+double(gen()%32001)-1000.*r+10000*(picked[a.source]&&picked[a.dest]),j});
         }
         return z.any();
       };
       if(!add(seed))continue;
       int tries=0;
       while((int)picked.count()<K&&++tries<5*K){
          int x;
          if(links.empty()||gen()%8==0)x=gen()%min(N,2*n);
          else x=links.top().second,links.pop();
          add(x);
       }
       Seq cuts;for(int i=picked._Find_first();i<=n;i=picked._Find_next(i))cuts.push_back(i);
       ++rounds;
       if(trial(cuts,1.)<.00001)continue;
       if(sol.bill>capB*.9998){
          double bestMargin=margin,bestM=1,now=1;
          for(double mu:{3.,9.,27.,81.,243.}){
             now=mu;double z=trial(cuts,mu);
             if(z>=bestMargin)break;
             bestM=mu;bestMargin=z;
          }
          if(bestMargin<.00001)continue;
          if(bestM!=now)trial(cuts,bestM);
       }
       active++;spent=0;int old=updates;
       visit((1ULL<<m)-1,m,0,origin,0,margin);
       nodes+=spent;finished+=spent<maxWork;
       if(old!=updates)generate(until);
    }
    return best;
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto s=make_unique<Group>();double start=s->value(eval(p));if(start<0)return 4;
 auto q=s->run(p,sec()+atof(argv[2]));
 cerr<<setprecision(13)<<argv[1]<<" "<<s->rounds<<" "<<s->active<<" "<<s->finished<<" "<<s->nodes<<" "<<s->updates<<" "<<start<<" "<<s->high-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}
