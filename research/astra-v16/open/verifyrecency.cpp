#include "recency.hpp"
using namespace std;
int main(){
 mt19937 rnd(105321421);
 constexpr int N=12;
 long long paths=0;double err=0;
 for(int trial=0;trial<320;trial++){
    posterior::Recent<N> oracle;
    int idx[3][N],axis[N],len[3]{},n=3+rnd()%7;
    for(int x=0;x<n;x++){
       int a=axis[x]=x<3?x:rnd()%3;
       idx[a][len[a]++]=x;
    }
    for(int a=0;a<3;a++)idx[a][len[a]]=n;
    for(int x=0;x<n;x++)for(int y=0;y<x;y++)if(axis[x]!=axis[y]){
       double u=.001*(5+rnd()%990),v=.001*(5+rnd()%990);
       oracle.enter(x,y,u,v);
    }
    oracle.boundary(n);
    double Z=oracle.fit(n,len[0],len[1],len[2],idx[0],idx[1],idx[2]);
    double best=0;
    array<int,3> rank{0,1,2};
    int id=0;
    do{
       vector<int> order(axis,axis+n);sort(order.begin(),order.end());
       double total=0;
       do{
          int pos[3]{},seen[3]{};
          for(int i=0;i<3;i++)seen[rank[i]]=-1-i;
          double score=1;int step=0;
          for(int a:order){
             int x=idx[a][pos[a]++];
             for(int b=0;b<3;b++)if(a!=b&&pos[b]<len[b]){
                int y=idx[b][pos[b]];auto p=oracle.p[x][y];
                score*=seen[a]>seen[b]?p.a:p.b;
             }
             seen[a]=step++;
          }
          total+=score;paths++;
       }while(next_permutation(order.begin(),order.end()));
       best=max(best,total);
       double diff=abs(oracle.frame[0][id++]-total);
       err=max(err,diff);
       assert(diff<1.e-11);
    }while(next_permutation(rank.begin(),rank.end()));
    assert(abs(best-Z)<1.e-11&&Z<=1.+1.e-12);
 }
 cout<<setprecision(12)<<"models 320 histories 1920 permutations "<<paths<<" maximum_abs_error "<<err<<"\n";
}
