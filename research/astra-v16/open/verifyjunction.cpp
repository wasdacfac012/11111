#include "triangleflow.hpp"
using namespace std;
int main(){
 mt19937 rnd(1284942);
 constexpr int N=12;
 long long paths=0;double e=0,f=0;int tests=0;
 for(int trial=0;trial<900;trial++){
    posterior::Junction<N> oracle;
    int idx[3][N],axis[N],len[3]{},n=3+rnd()%7;
    for(int x=0;x<n;x++){
       int a=axis[x]=x<3?x:rnd()%3;
       idx[a][len[a]++]=x;
    }
    for(int a=0;a<3;a++)idx[a][len[a]]=n;
    for(int x=0;x<n;x++)for(int y=0;y<x;y++)if(axis[x]!=axis[y]){
       double u=10+rnd()%100,v=10+rnd()%100;
       oracle.enter(x,y,u,v,rnd()%4!=0,true);
    }
    oracle.boundary(n);
    double Z=oracle.fit(n,len[0],len[1],len[2],idx[0],idx[1],idx[2]);
    vector<int> order(n);iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](int i,int j){return axis[i]<axis[j];});
    for(int&x:order)x=axis[x];
    double total=0,mean[N][N]{};
    do{
       int pos[3]{};vector<pair<int,int>> mark;
       double score=1;
       for(int a:order){
          int x=idx[a][pos[a]++];
          for(int b=0;b<3;b++)if(a!=b&&pos[b]<len[b]){
             int y=idx[b][pos[b]];
             mark.emplace_back(x,y);score*=oracle.p[x][y];
          }
       }
       for(auto [x,y]:mark)mean[x][y]+=score;
       total+=score;paths++;
    }while(next_permutation(order.begin(),order.end()));
    assert(total>0&&abs(total-Z)<1.e-11&&Z<1.000001);e=max(e,abs(total-Z));
    for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(axis[x]!=axis[y]){
       double err=abs(mean[x][y]/total-oracle.fixed[x][y]);
       assert(err<1.e-10);f=max(err,f);tests++;
    }
 }
 cout<<setprecision(12)<<"models 900 paths "<<paths<<" marginals "<<tests<<" Zmaxerr "<<e<<" Mmaxerr "<<f<<"\n";
}
