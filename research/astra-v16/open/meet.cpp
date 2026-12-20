#include "io.hpp"
#include "meet.hpp"
int main(int argc,char**argv) {
 using namespace routing;
 AstraTextReader inp;if(!inp.load())return 1;
 vector<Seq> p; ifstream f(argv[1]);string line;
 while(getline(f,line)){
   stringstream ss(line);Seq path;int x;
   while(ss>>x)path.push_back(x);if(int(path.size())==n&&eval(path).bill<=capB)p.push_back(path);
 }
 if(p.size()<2)return 2;
 auto G=make_unique<meet16::Product>();
 auto score=[&](const Seq&x){return 100.*G->score(eval(x))/max(1,Q+100000*(n-1));};
 stable_sort(p.begin(),p.end(),[&](const Seq&a,const Seq&b){return score(a)>score(b);});
 Seq best=p.front();
 double orig=score(best);
 for(int i=1;i<(int)p.size()&&sec()<3.90;i++){
   if(!G->solve(best,p[i],3.90,4500000))continue;
   double inc=score(G->route)-score(best);
   cerr<<setprecision(12)<<i<<' '<<G->m<<' '<<G->states<<' '<<G->nodes<<' '<<inc<<' '<<sec()<<'\n';
   if(inc>1.e-10)best=G->route;
 }
 cerr<<setprecision(12)<<orig<<' '<<score(best)<<' '<<score(best)-orig<<' '<<sec()<<'\n';
 for(int i:best)cout<<i+1<<' ';cout<<'\n';
}
