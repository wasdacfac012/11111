#include "reader.hpp"
#include "fork.hpp"
using namespace routing;
int main(){
 mt19937 g(15076312);
 auto s=make_unique<forked::Solver>();
 long long assignments=0,pass=0,relaxed=0,wins=0,branches=0;
 double worst=0;
 constexpr double tol=1e-5;
 for(int z=0;z<550;z++){
   n=3+g()%8;Q=n*50000;capB=30000000000LL;invB=1./capB;
   Seq p(n);iota(p.begin(),p.end(),0);Seq q=p;shuffle(q.begin(),q.end(),g);
   vector<int> pos(n);for(int i=0;i<n;i++)pos[q[i]]=i;
   for(int i=0;i<n;i++){
      pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();
      job[i]={(int)(g()%50001),(int)(g()%10000+1)};
      Lo[i]=z%2?g()%(i+1):0;Hi[i]=z%2?n-1-g()%(n-i):n-1;
      for(int j=0;j<i;j++)if(pos[j]<pos[i]&&z%3&&g()%4==0){
        pre[i].push_back(j);post[j].push_back(i);preds[i][j]=1;preds[i]|=preds[j];
      }
      for(int j=0;j<i;j++)if(preds[i][j])succs[j][i]=1;
      for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
      arc[n][i]=arc[i][n]={};
   }
   int a=z%2?0:g()%(n-1),b=min(n,a+2+int(g()%6));
   int m=b-a,M=1<<m;double mu=1+g()%10;
   s->reset(p,mu);s->setup(a,b,q);
   s->until=1e99;s->maxsteps=200000;
   vector<double> value(M);double optimum=0;
   for(int u=0;u<M;u++){
      assignments++;
      value[u]=s->score(u);if(value[u]<-1e40)continue;
      pass++;optimum=max(optimum,value[u]);
   }
   for(int trial=0;trial<4;trial++){
      int yes=trial?int(g()%M)&int(g()%M):0;
      int no=trial?int(g()%M)&int(g()%M)&(~yes):0;
      for(int i=0;i<m;i++){
         s->pi[i]=int(g()%100000)-50000;
         for(int j=i+1;j<m;j++){
            s->alpha[i][j]=double(g()%101)/100.;
            if(s->prior[j]>>i&1)s->nu[i][j]=g()%30000;
         }
      }
      double bound=s->dual(yes,no);
      double best=forked::NEG;
      double left[2][forked::K],right[2][forked::K];
      for(int i=0;i<2;i++)fill_n(left[i],m,forked::NEG),fill_n(right[i],m,forked::NEG);
      for(int u=0;u<M;u++){
         if((u&yes)!=yes||(u&no))continue;
         assert(value[u]<-1e40||bound+tol>=value[u]);
         for(int v=0;v<M;v++){
            if((v&no)!=no||(v&yes)||__builtin_popcount(u)+__builtin_popcount(v)!=m)continue;
            int x=a?p[a-1]:n,y=b<n?p[b]:n,t=a,e=b;double z0=0;bool ok=true;
            for(int i=0;i<m;i++)if(u>>i&1){
               int j=s->jobs[i];if(Lo[j]>t||Hi[j]<t)ok=false;
               z0+=s->gain[x][j]+s->rowL[i];x=j;t++;
            }
            for(int i:s->ri)if(v>>i&1){
               int j=s->jobs[i];--e;if(Lo[j]>e||Hi[j]<e)ok=false;
               z0+=s->gain[j][y]+s->rowR[i];y=j;
            }
            if(!ok||(x==y&&x!=n)||(x!=n&&y!=n&&(preds[x][y]||(succs[x]&preds[y]).any())))continue;
            z0+=s->gain[x][y];relaxed++;best=max(best,z0);
            for(int i=0;i<m;i++){
               auto &l=left[u>>i&1][i];l=max(l,z0);
               auto &r=right[v>>i&1][i];r=max(r,z0);
            }
         }
      }
      if(best<-1e40){assert(bound<-1e40);continue;}
      assert(abs(best+s->constant-bound)<tol);
      for(int i=0;i<m;i++){
         auto check=[&](double a,double b){
           if(a<-1e40&&b<-1e40)return;
           worst=max(worst,abs(a-b));assert(abs(a-b)<tol);
         };
         check(left[0][i],s->left.omit[i]);check(left[1][i],s->left.take[i]);
         check(right[0][i],s->right.omit[i]);check(right[1][i],s->right.take[i]);
      }
   }
   s->reset(p,mu);s->setup(a,b,q);
   s->branch(0,0);branches+=s->visits;
   assert(s->visits<s->maxsteps);assert(abs(optimum-s->bestScalar)<tol);
   wins+=optimum>tol;
 }
 cout<<"instances=550 binary_assignments="<<assignments<<" structurally_legal="<<pass<<" relaxed="<<relaxed<<" max_marginal_error="<<worst<<" scalar_positive="<<wins<<" visited="<<branches<<" discrepancies=0\n";
}
