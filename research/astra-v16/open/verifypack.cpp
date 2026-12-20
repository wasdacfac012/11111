#include "triangleflow.hpp"
using namespace std;
int main(){
 mt19937 rng(5910342);constexpr int N=12;
 int checked=0,zero=0,packed=0;double worst=0;
 long long permutations=0;
 for(int test=0;test<400;test++){
    int m=4+rng()%3,n=m+rng()%(9-m),axis[N]{},length[N]{},ord[N][N];
    posterior::Junction<N> u;
    for(int x=0;x<n;x++){
        int a=axis[x]=x<m?x:rng()%m;ord[a][length[a]++]=x;
    }
    for(int a=0;a<m;a++)ord[a][length[a]]=n;
    for(int x=0;x<n;x++)for(int y=0;y<x;y++)if(axis[x]!=axis[y]){
        double a=1.+rng()%6,b=1.+rng()%6;
        u.enter(x,y,a,b,true,true);
    }
    u.boundary(n);
    struct T{int a,b,c;double z;};
    vector<T> sets;double frac=1;
    for(int a=0;a<m;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++){
       double z=u.fit(n,length[a],length[b],length[c],ord[a],ord[b],ord[c]);
       frac*=pow(z,1./(m-2));
       sets.push_back({a,b,c,z});checked++;
    }
    sort(sets.begin(),sets.end(),[](const T&x,const T&y){return x.z<y.z;});
    bool use[N][N]{};double upper=1;
    for(auto [a,b,c,z]:sets)if(!use[a][b]&&!use[b][c]&&!use[a][c]){
        use[a][b]=use[b][c]=use[a][c]=true;upper*=z;packed++;
    }
    vector<int> order(axis,axis+n);
    sort(order.begin(),order.end());
    double Z=0;
    do{
       int rank[N]{};double prob=1;
       for(int a:order){
           int x=ord[a][rank[a]++];
           for(int b=0;b<m;b++)if(a!=b&&rank[b]<length[b])prob*=u.p[x][ord[b][rank[b]]];
       }
       permutations++;Z+=prob;
    }while(next_permutation(order.begin(),order.end()));
    if(Z==0)zero++;
    worst=max(worst,Z-min(frac,upper));assert(worst<1.e-6);
 }
 cout<<"models 400 triples "<<checked<<" packed "<<packed<<" global_orders "<<permutations<<" zero "<<zero<<" positive_gap "<<worst<<"\n";
}
