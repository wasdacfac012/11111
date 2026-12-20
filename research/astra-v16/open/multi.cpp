#include "io.hpp"
#include "multi.hpp"
int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader inp;if(!inp.load())return 2;
 vector<Seq> p;ifstream f(argv[1]);string line;
 while(getline(f,line)){
   stringstream ss(line);Seq path;int x;
   while(ss>>x)path.push_back(x);if(int(path.size())==n&&eval(path).bill<=capB)p.push_back(path);
 }
 if(p.size()<2)return 2;
 auto G=make_unique<multi16::Family>();
 auto score=[&](const Seq&x){return 100.*G->score(eval(x))/max(1,Q+100000*(n-1));};
 stable_sort(p.begin(),p.end(),[&](const Seq&a,const Seq&b){return score(a)>score(b);});
 p.erase(unique(p.begin(),p.end()),p.end());Seq best=p.front();
 double orig=score(best),until=argc<3?2.0:atof(argv[2]);
 int wins=0,done=0,tried=0;int cap=argc<4?1500000:atoi(argv[3]);int maxp=0;
 for(int j=2;j<(int)p.size()&&sec()<until;j++)for(int i=1;i<j&&sec()<until;i++){
   vector<Seq> S{best,p[i],p[j]};++tried;
   if(!G->solve(S,until,cap))continue;
   ++done;double inc=score(G->route)-score(best);
   cerr<<setprecision(12)<<i<<','<<j<<','<<G->m<<','<<G->graph.size()<<','<<G->graph[G->root].sets<<','<<G->graph[G->root].labels<<','<<inc<<','<<sec()<<'\n';
   maxp=max(maxp,(int)S.size());
   if(inc>1.e-10)best=G->route,wins++;
 }
 cerr<<setprecision(12)<<orig<<','<<score(best)<<','<<score(best)-orig<<','<<p.size()<<','<<tried<<','<<done<<','<<wins<<','<<maxp<<','<<sec()<<'\n';
 for(int i:best)cout<<i+1<<' ';cout<<'\n';
}
