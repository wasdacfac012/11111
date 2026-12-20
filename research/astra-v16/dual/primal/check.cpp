#define ROUTE_LIB
#include "route.cpp"
using namespace blockwalk;
int main(){
 mt19937 rng(184702);
 long long permutations=0,searches=0;
 auto w=make_unique<Window>();
 double peakerr=0;
 for(int b=0;b<154;++b){
   int m=2+b%7;
   int l=rng()%2,r=rng()%2;n=l+r;
   Seq cuts{l};
   for(int a=0;a<m;++a)cuts.push_back(cuts.back()+1+rng()%3);
   n=r+cuts.back();Q=50000*n;fixedBill=1524000;capB=30000000000LL;invB=1./capB;
   memset(arc,0,sizeof arc);
   for(int i=0;i<n;++i){
      job[i]={I64(rng()%50001),I64(rng()%10000+1)};
      Lo[i]=0;Hi[i]=n-1;
      for(int j=0;j<n;++j)arc[i][j]={int(rng()%100001),int(rng()%1001)};
   }
   Seq s(n);iota(s.begin(),s.end(),0);shuffle(s.begin(),s.end(),rng);
   Sol v=eval(s);
   for(int rev=0;rev<2;++rev){
      w->centered=b&1;
      w->setup(s,v,cuts,rev);w->assignment();
      int init[M];iota(init,init+m,0);
      double best=neg,anchor=w->val(init);
      auto cross=[&](int* path){
         D d=0,z=0;
         for(int k=0;k<m;++k){
            auto&b=w->h[path[k]];
            D p=0;
            for(int t=b.begin;t<b.end;++t)p+=job[s[t]].fee;
            z+=(rev?-p:p)*d;
            d+=b.mass;
         }
         return z;
      };
      double base=cross(init);
      do{
         ++permutations;
         Seq q=s;int i=l;
         for(int j=0;j<m;++j){
            auto&x=w->h[init[rev?m-j-1:j]];
            for(int k=x.begin;k<x.end;++k)q[i++]=s[k];
         }
         Sol z=eval(q);
         if(z.bill-v.bill!=cross(init)-base)abort();
         double targ=1000.*((z.arcs.gain-v.arcs.gain)/w->H-(z.arcs.risk-v.arcs.risk)/500000.);
         int a[M];iota(a,a+m,0);
         auto transport=[&](int* seq){
             D c=0;int t=0;
             for(int k=0;k<m;++k){
                 auto&y=w->h[seq[k]];
                 c+=y.fee*t;t+=y.d;
             }
             return c*w->scale*invB*1000.;
         };
         D err=abs(targ-transport(init)+transport(a)-w->val(init)+anchor);
         peakerr=max(err,peakerr);if(err>1.e-7)abort();
         best=max(w->val(init),best);
      }while(next_permutation(init,init+m));
      for(int phase=0;phase<2;++phase){
         if(phase)for(int j=0;j<m;++j)w->price[j]+=int(rng()%1000)*.03;
         int counts[M];auto top=w->solve(counts);
         if(top<best-1e-8)abort();
         w->rem=5000000;w->wall=100000;w->floorScore=anchor;
         w->search(0,0,-1,(1ULL<<m)-1,accumulate(w->price,w->price+m,0.));
         if(abs(w->floorScore-best)>1.e-8||w->rem<=0)abort();
         ++searches;
      }
   }
 }
 cout<<"PASS 154 cases m=2..8 permutation comparisons "<<permutations<<" exact surrogate searches "<<searches<<" peak discrepancy "<<peakerr<<"\n";
}
