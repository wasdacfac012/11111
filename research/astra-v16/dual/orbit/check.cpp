#define SELFTEST
#include "orbit.cpp"
int main(){
 using namespace orbit;
 mt19937_64 r(931712);
 int tests=0,checks=0,legal=0,nonuniform=0,positive=0;
 long long perms=0;
 for(n=3;n<=9;n++)for(int test=0;test<160;test++){
   ++tests;
   Q=r()%900000;capB=1000000000000LL;fixedBill=1+r()%2000000;
   Seq p(n),q(n);
   iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),r);q=p;
   for(int i=0;i<n/2;i++){
     int l=r()%n,j=r()%n;if(l>j)swap(l,j);
     int k=l+r()%(j-l+1);rotate(q.begin()+l,q.begin()+k,q.begin()+j+1);
   }
   int ip[Max],iq[Max];
   for(int i=0;i<n;++i){
       ip[p[i]]=i;iq[q[i]]=i;
       preds[i].reset();
       job[i]={I64(r()%50001),I64(1+r()%10000)};
       arc[i][n]=arc[n][i]={};
       for(int j=0;j<n;j++)arc[i][j]={int(r()%100001),int(r()%1001)};
   }
   for(int i=0;i<n;i++){
       int lo=min(ip[i],iq[i]),hi=max(ip[i],iq[i]);
       Lo[i]=r()%(lo+1);Hi[i]=hi+r()%(n-hi);
       for(int j=0;j<n;j++)if(ip[j]<ip[i]&&iq[j]<iq[i]&&r()%4==0)preds[i].set(j);
   }
   capB=max(read_cost(p).bill,read_cost(q).bill)+test%3;
   Orbit a;a.make(p,q,.15,r);
   assert(a.materialize(0)==p&&a.materialize((1u<<a.k)-1)==q);
   for(int i=0;i<a.m;i++){
      auto u=a.b[i],v=a.b[a.perm[i]];if(u.end-u.begin!=v.end-v.begin){++nonuniform;break;}
   }
   LD best=-1;
   set<Seq> all;
   a.visit([&](unsigned m,Cost f){
      ++checks;
      Seq s=a.materialize(m);
      assert(all.insert(s).second);
      Cost z{fixedBill,0,0};bool w=true;
      for(int i=0;i<n;++i){
          int j=s[i];w&=Lo[j]<=i&&i<=Hi[j];
          if(i)z=z+orbit::link(s[i-1],j);
          for(int t=0;t<i;t++)z.bill+=job[s[t]].tok*job[j].fee;
      }
      assert(z==f&&a.windows(m)==w);if(read_cost(s).bill<=capB){++legal;best=max(best,z.value());}
   });
   Run run;run.accept(p,read_cost(p));run.accept(q,read_cost(q));LD initial=run.high;
   run.step(a);assert(abs(run.high-best)<1.e-14);positive+=run.high>initial;
   if(test<20){
      Seq x(n);iota(x.begin(),x.end(),0);
      int got=0;
      do{
        ++perms;int pick[K];fill_n(pick,K,-1);bool ok=true;
        for(int j=0,h=0;j<a.m&&ok;++j){
           if(h>=n){ok=false;break;}int b=j;
           if(a.b[b].first!=x[h])b=a.perm[j];
           if(a.color[j]>=0){
              int &c=pick[a.color[j]];
              if(c!=-1&&c!=(b!=j)){ok=false;break;}
              c=b!=j;
           }
           for(int w=a.b[b].begin;w<a.b[b].end;w++)if(h>=n||p[w]!=x[h++]){ok=false;break;}
        }
        if(ok)++got;
        assert(bool(all.count(x))==ok);
      }while(next_permutation(x.begin(),x.end()));
      assert(got==(1<<a.k));
   }
 }
 cout<<"PASS samples "<<tests<<" n 3..9 masks "<<checks<<" legal "<<legal<<" variable "<<nonuniform<<" positive "<<positive<<" permutations "<<perms<<"\n";
}
