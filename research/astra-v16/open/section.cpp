#include "io.hpp"
#include "multi.hpp"
namespace merge16 {
using namespace routing;
using multi16::Family;
struct Cross {
  Family F;
  Seq elite;
  vector<Seq> pool;
  double until;
  int checks=0,done=0,accepted=0,cap=220000,peak=0,largest=0;
  long long work=0;
  bool alternate(int l,int r){
    if(sec()>=until||r-l<4)return false;
    bool keep[Max]={};int pos[Max];
    for(int i=l;i<r;i++){keep[elite[i]]=true;pos[elite[i]]=i;}
    vector<Seq> P{elite};
    int crossing[Max]={};
    for(auto&p:pool){
      Seq q=elite;int k=l;
      for(int j:p)if(keep[j])q[k++]=j;
      if(q==elite||eval(q).bill>capB)continue;
      int diff[Max+1]={};
      for(int i=l;i<r;i++)if(pos[q[i]]>i){++diff[i];--diff[pos[q[i]]];}
      for(int i=l,x=0;i<r;i++){x+=diff[i];crossing[i]+=x;}
      P.push_back(move(q));
    }
    if(P.size()<2)return false;
    ++checks;
    if(F.solve(P,until,cap)){
      largest=max(largest,r-l);peak=max(peak,int(P.size()));++done;work+=F.graph[F.root].labels;
      if(F.score(eval(F.route))>F.score(eval(elite))+1.e-9){++accepted;elite=F.route;return true;}
      return false;
    }
    if(sec()>=until||r-l<10)return false;
    int b=(l+r)/2;
    for(int i=l+(r-l)/3;i<=r-(r-l)/3;i++)if(crossing[i]<crossing[b])b=i;
    int overlap=min((r-l)/5,1+(crossing[b]+int(P.size())-1)/int(P.size()));
    bool improved=alternate(l,b+overlap);
    return alternate(b-overlap,r)||improved;
  }
};
}
int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader inp;if(!inp.load()||!freeRun)return 2;
 vector<Seq> p;ifstream f(argv[1]);string line;
 while(getline(f,line)){
   stringstream ss(line);Seq path;int x;
   while(ss>>x)path.push_back(x);if(int(path.size())==n&&eval(path).bill<=capB)p.push_back(path);
 }
 if(p.size()<2)return 2;
 auto G=make_unique<merge16::Cross>();
 auto score=[&](const Seq&x){return 100.*G->F.score(eval(x))/max(1,Q+100000*(n-1));};
 for(int i=2;i<4;i++){
   ifstream f2(argv[i]);Seq q(n);for(int&x:q){f2>>x;--x;}
   if(eval(q).bill>capB)return 3;
   p.push_back(q);
 }
 stable_sort(p.begin(),p.end(),[&](const Seq&a,const Seq&b){return score(a)>score(b);});
 p.erase(unique(p.begin(),p.end()),p.end());G->elite=p.front();G->pool=p;
 double orig=score(G->elite);G->until=argc<5?1.2:atof(argv[4]);G->cap=argc<6?220000:atoi(argv[5]);
 G->alternate(0,n);
 cerr<<setprecision(12)<<orig<<','<<score(G->elite)<<','<<score(G->elite)-orig<<','<<p.size()<<','<<G->checks<<','<<G->done<<','<<G->accepted<<','<<G->peak<<','<<G->largest<<','<<G->work<<','<<sec()<<'\n';
 for(int i:G->elite)cout<<i+1<<' ';cout<<'\n';
}
