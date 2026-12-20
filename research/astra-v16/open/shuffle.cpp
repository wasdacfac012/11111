#include "io.hpp"
#include "shuffle.hpp"
using namespace interlace16;
double pts(const Sol&s){
  if(s.bill>capB)return 0;
  return 100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-s.bill*invB-2.e-6*s.arcs.risk);
}
int main(int argc,char**argv){
   AstraTextReader input;if(!input.load()||!input.finish())return 2;
   vector<Seq> pool;mt19937 rng(572146);
   Seq anchor;double score=0;
   for(int k=1;k<argc;k++){
       ifstream f(argv[k]);Seq p(n);
       for(auto&x:p){if(!(f>>x))return 3;--x;}
       double v=pts(eval(p));
       if(v==0)continue;
       if(v>score){score=v;anchor=p;}
       if(find(pool.begin(),pool.end(),p)==pool.end())pool.push_back(p);
   }
   if(!score)return 4;
   int H=Q+eval(anchor).arcs.gain;
   Seq ans=anchor;double best=score;
   for(int rep=0;rep<10;rep++){
      Mask group;
      if(rep%3==0)for(int i=0;i<n;i++)group[anchor[i]]=rep?((i/(rep/3+1))&1):(i&1);
      else if(rep%3==1){
         for(int u:topo){
            if(pre[u].empty())group[u]=rng()&1;
            else group[u]=group[pre[u][rng()%pre[u].size()]];
         }
      }else for(int i=0;i<n;i++)group[i]=rng()&1;
      if(group.none()||group.count()==size_t(n))for(int i=0;i<n;i++)group[i]=rng()&1;
      Product P;
      double start=sec();auto p=P.solve(pool,group,H);
      double dt=sec()-start;
      Sol a=eval(p);double v=pts(a);
      if(v>best){best=v;ans=p;}
      cerr<<rep<<' '<<pool.size()<<' '<<P.A.v.size()<<' '<<P.B.v.size()<<' '<<P.seams<<' '<<P.states<<' '<<P.labels<<' '<<P.relaxations<<' '<<P.complete<<' '<<setprecision(13)<<score<<' '<<v<<' '<<v-score<<' '<<dt<<'\n';
   }
   for(auto x:ans)cout<<x+1<<' ';cout<<'\n';
}
