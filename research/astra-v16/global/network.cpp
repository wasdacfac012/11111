#include "reader.hpp"
#include "network.hpp"
#include "activate.hpp"
using namespace routing;
struct Population:network::Solver{
 mt19937 g{15076213};
 activation::Project gen;
 vector<Seq> parents;
 long long runs=0;
 Seq improve(Seq p,double limit){
    if(joint)slots();
    auto prepare=[&](){
       gen.collect(p,limit);
       sort(gen.choices.begin(),gen.choices.end(),[](auto&a,auto&b){return a.merit>b.merit;});
    };
    prepare();nodeLimit=32000;
    while(sec()<limit-.006){
       clear(p);
       int size=min<int>(parents.size(),2+g()%5);
       if(!parents.empty()&&runs%4!=3&&!defects){
         Seq order(parents.size());iota(order.begin(),order.end(),0);
         if(runs>0)shuffle(order.begin(),order.end(),g);
         for(int j=0;j<size;j++)add(parents[order[j]]);
       }
       int target=(2.05+g()%160*.01)*n;
       if(defects){
           shuffle(order,order+n+1,g);target=n+1+min(n,90+int(g()%500));
           if(runs%3==0&&!parents.empty())add(parents[g()%parents.size()]);
       }
       if(runs%2||parents.empty()||defects){
          vector<pair<double,int>> candidates;
          int m=min<int>(9*n,gen.choices.size());
          for(int i=0;i<m;i++)candidates.push_back({gen.choices[i].merit+double(g()%70000),i});
          sort(candidates.rbegin(),candidates.rend());
          for(auto [price,i]:candidates){
             if(added>=target)break;
             add(gen.choices[i].q);
          }
       }
       ++runs;inner=(runs%4==0);orderBranch=runs%3==0;
       if(eval(p).bill>capB*.9998)rate*=1+g()%81;
       search(limit);
       if(best!=p){p=best;prepare();}
    }
    return p;
 }
};
#ifndef NETWORK_CORE
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto g=make_unique<Population>();double start=g->points(eval(p));if(start<0)return 4;
 if(argc>=4){
   ifstream h(argv[3]);Seq q(n);
   while(h.good()){
     for(int&i:q){if(!(h>>i))break;--i;}
     if(!h||eval(q).bill>capB)break;
     if(q!=p&&find(g->parents.begin(),g->parents.end(),q)==g->parents.end())g->parents.push_back(q);
   }
   sort(g->parents.begin(),g->parents.end(),[&](auto&a,auto&b){return g->points(eval(a))>g->points(eval(b));});
 }
 if(!g->parents.empty()&&g->points(eval(g->parents[0]))>start){
    swap(p,g->parents[0]);start=g->points(eval(p));
 }
 g->dynamic=argc>=5&&(atoi(argv[4])&1);g->charged=argc>=5&&(atoi(argv[4])&2);g->defects=argc>=5&&(atoi(argv[4])&4);
 g->joint=argc>=5&&(atoi(argv[4])&8);if(g->joint)g->charged=true;
 auto q=g->improve(p,sec()+atof(argv[2]));
 cerr<<setprecision(13)<<argv[1]<<" "<<g->solves<<" "<<g->calls<<" "<<g->steps<<" "<<g->leaves<<" "<<g->wins<<" "<<start<<" "<<g->points(eval(q))-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}

#endif
