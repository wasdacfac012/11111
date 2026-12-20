#include "reader.hpp"
#include "axis.hpp"
#include "activate.hpp"
using namespace routing;
struct Mix{
 mt19937 gen{15076213};
 activation::Project project;
 axes::Solver s;
 int tries=0,solved=0,wins=0;
 long long total=0,covered=0;
 Seq improve(Seq p,double until){
    project.collect(p,until);double best=activation::points(p);
    while(!project.choices.empty()&&sec()<until-.003){
       int width=4+gen()%5;bool reverse=gen()%2;vector<Seq> pool{p};
       vector<pair<double,int>> ids;double noise=tries?40000.*project.unif():0;
       for(int j=0;j<(int)project.choices.size();j++)ids.emplace_back(project.choices[j].merit+noise*project.unif(),j);
       int r=min(96,(int)ids.size());partial_sort(ids.begin(),ids.begin()+r,ids.end(),greater<>());
       int maxstates=100000;
       for(int i=0;i<r&&sec()<until-.003;i++){
         pool.push_back(project.choices[ids[i].second].q);
         if(!s.cover(pool,pool.size(),width,reverse)||!s.allocate(maxstates,0,gen))pool.pop_back();
       }
       ++tries;
       if(pool.size()<=1){if(tries>5)break;continue;}
       s.cover(pool,pool.size(),width,reverse);
       if(!s.allocate(maxstates,150,gen))continue;
       auto q=s.solve(project.H,project.mu,until);if(q.empty())break;
       solved++;covered+=pool.size()-1;total+=s.volume;
       auto z=activation::points(q);if(z>best+1e-10){p=q;best=z;wins++;project.collect(p,until);}
    }
    return p;
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto g=make_unique<Mix>();double start=activation::points(p);if(start<0)return 4;
 auto q=g->improve(p,sec()+atof(argv[2]));
 cerr<<setprecision(13)<<argv[1]<<" "<<g->tries<<" "<<g->solved<<" "<<g->covered<<" "<<g->total<<" "<<g->wins<<" "<<start<<" "<<activation::points(q)-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}
