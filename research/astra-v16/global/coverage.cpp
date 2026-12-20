#include "reader.hpp"
using namespace routing;
using Bits=bitset<Max>;
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish()||argc<3)return 2;
 Seq p(n),q(n);
 ifstream a(argv[1]),b(argv[2]);for(int&x:p)a>>x,--x;for(int&x:q)b>>x,--x;
 assert(eval(p).bill<=capB&&eval(q).bill<=capB);
 int pos[Max],loss[Max],best[Max],list[Max];
 Bits front[Max],goal[Max];
 for(int i=0;i<n;i++){
    pos[q[i]]=i;front[i+1]=front[i];front[i+1].set(p[i]);goal[i+1]=goal[i];goal[i+1].set(q[i]);
 }
 for(int i=0;i<=n;i++)loss[i]=best[i]=(goal[i]&~front[i]).count();
 long long trials=0;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    int x=p[i],y=p[j];
    Bits pa=preds[x]|preds[y],su=succs[x]|succs[y];
    if((pa&su).any())continue;
    int which[Max];for(int t=i+1;t<j;t++)which[t]=pa[p[t]]?-1:su[p[t]]?1:0;
    for(int side=0;side<2;side++){
       int A=side?y:x,B=side?x:y;
       if(preds[A][B]||Lo[A]>=Hi[B]||Hi[A]+1<Lo[B])continue;
       int target=clamp((i+j)/2,max(Lo[A],Lo[B]-1),min(Hi[A],Hi[B]-1));
       for(int k:{i,j,target}){
          trials++;int l=i;
          for(int t=i+1;t<j;t++)if(which[t]<0||(!which[t]&&t<k))list[l++]=p[t];
          list[l++]=A;list[l++]=B;
          for(int t=i+1;t<j;t++)if(which[t]>0||(!which[t]&&t>=k))list[l++]=p[t];
          int d=loss[i];Bits used=front[i];
          for(int t=i;t<=j;t++){
             int v=list[t];
             d+=!used[q[t]];d-=pos[v]<=t;used.set(v);
             best[t+1]=min(best[t+1],d);
          }
          assert(d==loss[j+1]&&used==front[j+1]);
       }
    }
 }
 auto bound=[&](int*h){
    int gap=0,k=0,last=0,common=0;
    for(int i=1;i<=n;i++){
       if(!h[i])gap=max(gap,i-last),last=i,common++;
       if(i>=5)k=max(k,*min_element(h+i-4,h+i+1));
    }
    return array<int,3>{gap,k,common-1};
 };
 auto a1=bound(loss),a2=bound(best);
 cout<<n<<","<<trials;
 for(int x:a1)cout<<","<<x;for(int x:a2)cout<<","<<x;
 cout<<"\n";
}
