#include "eject_base.hpp"
using namespace eject;
int maxlow[N][N],minhigh[N][N];
long long one=0,two=0,geo1=0,geo2=0,unrestricted=0;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
 base=eval(order);if(base.bill>capB)return 3;
 prep();
 for(int i=0;i<=n;i++){
  maxlow[i][i]=-1;minhigh[i][i]=n;
  for(int j=i+1;j<=n;j++){
    maxlow[i][j]=max(maxlow[i][j-1],Lo[order[j-1]]);minhigh[i][j]=min(minhigh[i][j-1],Hi[order[j-1]]);
  }
 }
 bool ex=true;int byLayer[N]={};
 for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int h=b+1;h<=n;h++){
    if(relation(a,b,b,h))break;
    ++one;
    int t0=a+h-b,maxS=max(maxlow[0][a],maxlow[b][h]);
    int minH=minhigh[a][b];
    if(maxS<t0&&min(minH,minhigh[h][n])>=t0)++geo1;
    if(minH<=t0)continue;
    for(int d=h+1;d<n;d++){
      int mx=min(minH,minhigh[h][d]);if(mx<=t0)break;
      for(int e=d+1;e<=n&&e<=d+mx-t0;e++){
        if(relation(a,b,d,e)||relation(h,d,d,e))break;
        ++two;
        int t=t0+e-d;
        if(max(maxS,maxlow[d][e])<t&&minhigh[e][n]>=t){++geo2;byLayer[t]++;}
        if(geo2>=9000000){ex=false;goto done;}
      }
      if(((++unrestricted)&131071)==0&&sec()>2){ex=false;goto done;}
    }
 }
done:
 cout<<n<<","<<edges<<","<<ex<<","<<one<<","<<geo1<<","<<two<<","<<geo2<<","<<*max_element(byLayer,byLayer+n+1)<<","<<sec()<<"\n";
}
