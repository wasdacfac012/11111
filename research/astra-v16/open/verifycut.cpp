#include "cutrank.hpp"
using namespace std;
int main(){
 mt19937 r(1799143);int assignments=0;long long tested=0,inside=0;
 for(int rep=0;rep<300;rep++){
    int n=2+r()%6,b=2+r()%4;
    linecut::Model m(n,b);
    for(auto&c:m.data)c=r()%500;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
       if(r()%3==0)m.link.push_back({i,j,1+int(r()%100)});
       if(i<j&&r()%5==0)m.need.push_back({i,j});
    }
    vector<long long> price(b);for(auto&v:price)v=int(r()%80)-40;
    vector<int> q(n),out;
    long long best=1LL<<60;
    auto go=[&](auto&&self,int i)->void{
       if(i<n){for(int t=0;t<b;t++){q[i]=t;self(self,i+1);}return;}
       best=min(best,m.cost(q,price));assignments++;
    };
    go(go,0);auto z=m.solve(price,out);
    assert(z==best);
 }
 for(int rep=0;rep<300;rep++){
    int n=2+r()%7,a[10],b[10],c[10][10];vector<int> seq(n);
    for(int x=0;x<n;x++){
       seq[x]=x;a[x]=r()%100;b[x]=r()%50;
       for(int j=0;j<=n;j++)c[j][x]=int(r()%100000)-50000;
    }
    auto tok=[&](int x){return a[x];};auto val=[&](int y,int x,long long t){return c[y][x]-t*b[x];};
    auto eval=[&](const vector<int>& q){
       long long t=0,w=0;int last=n;for(int x:q){w+=val(last,x,t);last=x;t+=tok(x);}return w;
    };
    auto [value,order]=linecut::rearrange<4>(seq,tok,val);
    long long best=-(1LL<<60);
    do{
       tested++;bool ok=true;
       for(int x=0;x<n;x++)for(int y=x+1;y<n;y++)if(seq[x]>=seq[y]+4)ok=false;
       if(ok){inside++;best=max(best,eval(seq));}
    }while(next_permutation(seq.begin(),seq.end()));
    assert(best==value&&eval(order)==best);
 }
 cout<<"labels 300 assignments "<<assignments<<" order 300 permutations "<<tested<<" admitted "<<inside<<" errors 0\n";
}
