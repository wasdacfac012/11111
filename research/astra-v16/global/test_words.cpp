#include "reader.hpp"
#include "consensus.hpp"
using namespace routing;
int main(){
 auto w=make_unique<consensus::Envelope>();
 mt19937 gen(7841283);long long cases=0,tests=0;
 for(int it=0;it<600;it++){
   n=63+gen()%438;
   Seq p(n),q(n);iota(p.begin(),p.end(),0);q=p;
   for(int r=0;r<2*n;r++){
     int x=gen()%n,y=gen()%n;if(x>y)swap(x,y);
     if(y-x<34)swap(q[x],q[y]);
   }
   if(!w->prepare(p,q))continue;
   cases++;
   memset(w->upto,0,sizeof(w->upto));
   for(int i=1;i<=n;i++)for(int j=w->y[i];j<=n;j++)w->upto[j][i/64]|=1ULL<<(i%64);
   w->a[0]=n+1;
   for(int r=0;r<300;r++){
     int k=0,id=0;
     while(true){
       int u=w->a[k];const auto&list=w->children[u];if(list.empty())break;
       int child=list[gen()%list.size()];w->a[++k]=child;id+=w->jump[u][child];
     }
     w->a[k+1]=0;
     for(int h=1;h<=k;h++){
        int x=w->a[h],ref=0,prev=n+1;
        for(int j=n;j>=1;j--)if(j!=x){
            bool yes=false;
            for(int l=1;l<=k;l++)if(j<=w->a[l]&&w->y[j]<=w->y[w->a[l]]){yes=true;break;}
            if(yes&&w->y[j]>w->y[prev])ref+=w->jump[prev][j],prev=j;
        }
        assert(w->erase(id,h)==ref&&ref<id);tests++;
     }
   }
 }
 cout<<"large_instances="<<cases<<" checked_deletions="<<tests<<" mismatches=0\n";
}
