#include "livecut.hpp"
using namespace certmatch;
int main(int argc,char**argv){
 int count=argc>1?atoi(argv[1]):1000;
 mt19937 rng(734181);
 L cases=0,checked=0,gains=0,arcs=0,sharp=0,possible=0,oldSharp=0;
 int changes=0,rounds=0;L collected=0;
 for(int t=0;t<count;t++){
    int n=2+t%8,m=1<<n;
    auto p=make_unique<Table>();auto&q=*p;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
       L x=t%5==0?0:t%5==2?int(rng()%9)-4:int(rng()%10000)-5000;
       if(t%3==2&&rng()%4==0)x=inf;
       q.cost[i][j]=x;
    }
    if(!q.build(n,2*(1+t%7),t%4!=1))continue;
    ++cases;
    vector<L> exact(m*m,inf);exact[0]=0;
    for(int x=1;x<m;x++)for(int y=1;y<m;y++)if(__builtin_popcount(x)==__builtin_popcount(y)){
       int i=__builtin_ctz(x);
       for(int l=y;l;l&=l-1){
          int j=__builtin_ctz(l);
          L u=exact[(x^(1<<i))*m+(y^(1<<j))];
          if(q.cost[i][j]<inf&&u<inf)exact[x*m+y]=min(exact[x*m+y],u+q.cost[i][j]);
       }
    }
    vector<Table::State> states(1,q.root),next;
    Reprice lift;
    for(int k=n;k>0;k--){
       vector<Table::State*> ptr;
       vector<L> prior;
       for(auto &s:states)ptr.push_back(&s),prior.push_back(s.bound());
       lift.apply(q,ptr);
       next.clear();
       for(int a=0;a<(int)states.size();a++){
          auto &s=states[a];int x=0,y=0;
          for(int h=0;h<n;h++){
             int z=n+h;
             if(s.live[q.group[h]]&q.bit[h])x|=1<<h;
             if(s.live[q.group[z]]&q.bit[z])y|=1<<h;
          }
          ++checked;assert(prior[a]<=s.bound()&&s.bound()<=2*exact[x*m+y]);
          if(exact[x*m+y]!=inf){
             ++possible;sharp+=s.bound()==2*exact[x*m+y];oldSharp+=prior[a]==2*exact[x*m+y];
             gains+=prior[a]<s.bound();
          }
          for(int r=x;r;r&=r-1)for(int c=y;c;c&=c-1){
             int i=__builtin_ctz(r),j=__builtin_ctz(c);
             if(q.cost[i][j]>=inf)continue;
             L after=q.query(s,i,j);++arcs;
             assert(s.bound()<=2*q.cost[i][j]+after);
             assert(after<=2*exact[(x^(1<<i))*m+(y^(1<<j))]);
             if(rng()%4==0||next.empty()){
                next.push_back(s);q.erase(next.back(),i,j);assert(next.back().bound()==after);
             }
          }
       }
       if(next.empty())break;
       shuffle(next.begin(),next.end(),rng);next.resize(min<int>(next.size(),1+rng()%6));
       states.swap(next);
    }
    changes+=lift.updated;rounds+=lift.rounds;collected+=lift.collected;
 }
 cout<<"{\"attempted\":"<<count<<",\"cases\":"<<cases<<",\"states\":"<<checked<<",\"feasible\":"<<possible
 <<",\"improved\":"<<gains<<",\"previous_exact\":"<<oldSharp<<",\"now_exact\":"<<sharp<<",\"transitions\":"<<arcs
 <<",\"updates\":"<<changes<<",\"rounds\":"<<rounds<<",\"collected\":"<<collected<<"}\n";
}
