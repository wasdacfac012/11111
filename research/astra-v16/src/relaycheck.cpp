#include "io.hpp"
#include "relay.hpp"
int main(){
 using namespace routing;
 mt19937 gen(6211435);long long orders=0,candidates=0,legal=0;
 auto r=make_unique<relay16::Relay>();
 for(int test=0;test<600;test++){
   n=2+test%7;capB=100000000000LL;invB=1./capB;Q=328976;fixedBill=423854;flat=test%3==0;
   Seq ref(n);iota(ref.begin(),ref.end(),0);
   for(int i=0;i<=n;i++){
      preds[i].reset();succs[i].reset();post[i].clear();pre[i].clear();
      job[i]={gen()%50001LL,1+gen()%9999LL};if(flat)job[i].tok=job[i].fee*4;
      for(int j=0;j<=n;j++)arc[i][j]=(i==n||j==n)?Link{}:Link{int(gen()%100001),int(gen()%1001)};
   }
   for(int i=0;i<n;i++){
      Lo[i]=gen()%(i+1);Hi[i]=i+gen()%(n-i);
      if(test%4==0)Lo[i]=0,Hi[i]=n-1;
      for(int j=0;j<i;j++)if(gen()%6==0){
         preds[i][j]=1;preds[i]|=preds[j];post[j].push_back(i);pre[i].push_back(j);
      }
   }
   do{
      ++orders;auto s=eval(ref);if(s.bill>capB)continue;
      ++legal;
      if(legal%97!=1&&test>60)continue;
      r->ans=s;r->base=r->val(s);r->H=Q+s.arcs.gain;r->price=r->H*invB;
      relay16::Path path{};path.full=s;path.a[0]=path.a[n+1]=n;
      copy(ref.begin(),ref.end(),path.a+1);
      for(int e=0;e<=n;e++){
        path.e=e;vector<relay16::Move> out;auto before=r->moves;
        r->expand<true>(path,0,1,0,out);
        long long expected=0;
        for(int l=0;l<n;l++)for(int m=l+1;m<n;m++)for(int j=m+1;j<=n;j++){
           if(l!=e&&j!=e)continue;
           auto q=ref;rotate(q.begin()+l,q.begin()+m,q.begin()+j);
           expected+=eval(q).bill!=INF;
        }
        if(expected!=r->moves-before)return 4;
        candidates+=expected;
      }
   }while(next_permutation(ref.begin(),ref.end()));
 }
 cout<<"PASS 600 cases permutations "<<orders<<" feasible "<<legal<<" audited interval moves "<<candidates<<endl;
}
