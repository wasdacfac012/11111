#include "core.hpp"
int main(){
 using namespace bridge;
 mt19937_64 rnd(932295);long long cases=0,orders=0,feasible=0,bound=0,ident=0,slots=0,dist=0,skips=0,strict=0;
 double err=0,merr=0;
 for(n=2;n<=8;++n)for(int trial=0;trial<20;trial++){
   ++cases;
   topo.clear();Q=0;capB=10000000000LL;fixedBill=0;
   for(int i=0;i<=n;i++){
     pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();ch[i].clear();
     fill_n(need[i],K,0);fill_n(unary[i].begin(),n+1,0);fill_n(chainV[i].begin(),n+1,0);
   }
   for(int i=0;i<n;i++){
      topo.push_back(i);Q+=rnd()%100001;
      auto f=I64(rnd()%10000+1);
      job[i]={trial%5==0?3*f:trial%5==1?I64(i%2?0:50000):I64(rnd()%50001),f};
      Lo[i]=trial%2?rnd()%(i+1):0;Hi[i]=trial%2?i+rnd()%(n-i):n-1;
      for(int j=0;j<i;j++)if(trial%4&&rnd()%4==0){
         pre[i].push_back(j);post[j].push_back(i);preds[i]|=preds[j];preds[i].set(j);
      }
      for(int j=0;j<n;j++)price[i][j]=(int(rnd()%2001)-1000)/100.;
   }
   T=27;assert(cover());prepare();
   auto fee=[&](int i,int j){return job[i].tok*job[j].fee;};
   I64 base=0;for(int i=0;i<n;++i)for(int j=0;j<i;++j)base+=min(fee(i,j),fee(j,i));
   I64 least[9][9];for(int i=0;i<n;i++)for(int j=0;j<n;j++)least[i][j]=LLONG_MAX;
   for(int u=0;u<n;u++)for(int c=0;c<k;c++){
     for(int d=0;d<=len[c];d++){
       I64 ref=0;
       for(int h=0;h<len[c];h++){
          int v=ch[c][h];I64 x=fee(u,v),y=fee(v,u);
          ref+=(h<d?y:x)-min(x,y);
       }
       err=max(err,abs(cost[u][c][d]-ref*.5*den));++ident;
     }
   }
   Seq p=topo;
   do{
      ++orders;vector<I64> e(n);I64 real=0;bool ok=true;int rank[9];
      for(int t=0;t<n;t++)rank[p[t]]=t;
      for(int t=0;t<n;t++){
        int u=p[t];if(t<Lo[u]||t>Hi[u])ok=false;
        for(int v:pre[u])if(rank[v]>t)ok=false;
        for(int j=t+1;j<n;j++){
           int v=p[j];I64 a=fee(u,v),d=a-min(a,fee(v,u));
           real+=a;e[u]+=d;e[v]+=d;
        }
      }
      for(int t=0;t<n;t++){
        int u=p[t];least[t][u]=min(least[t][u],e[u]);
        assert(unary[t][u]<=.5*den*e[u]+1.e-8);
        ++bound;
      }
      if(!ok)continue;
      ++feasible;double sum=0,un=0;int left[K]={},right[K]={};
      for(int t=0;t<n;t++){
        int u=p[t],v=p[n-1-t];double x=0,y=0;
        for(int c=0;c<k;c++){
           x+=cost[u][c][left[c]];
           y+=cost[v][c][len[c]-right[c]];
        }
        err=max({err,abs(x-.5*den*e[u]),abs(y-.5*den*e[v])});
        sum+=x;un+=unary[t][u];++left[owner[u]];++right[owner[v]];
      }
      err=max(err,abs(sum-den*(real-base)));strict+=sum-un>1.e-8;
   }while(next_permutation(p.begin(),p.end()));
   for(int i=0;i<n;i++)for(int j=0;j<n;j++){err=max(err,abs(unary[i][j]-.5*den*least[i][j]));++slots;}
   double expected=0;
   double value=chain();
   for(int c=0;c<k;++c){
      double b[9][9]={},z=0;
      for(int mask=0;mask<(1<<n);mask++)if(__builtin_popcount(mask)==len[c]){
          int h=0;double w=0;bool ok=true;
          for(int t=0;t<n;t++)if(mask>>t&1){
             int u=ch[c][h++];if(t<Lo[u]||t>Hi[u])ok=false;
             w-=price[t][u]+unary[t][u];
          }
          if(!ok)continue;
          ++skips;double wt=exp(w/T);z+=wt;h=0;
          for(int t=0;t<n;t++)if(mask>>t&1)b[t][ch[c][h++]]+=wt;
      }
      assert(z>0);expected+=T*log(z);
      for(int h=0;h<len[c];h++)for(int t=0;t<n;t++){
         int u=ch[c][h];merr=max(merr,abs(marg[t][u]-b[t][u]/z));++dist;
      }
   }
   err=max(err,abs(expected-value));assert(err<1.e-7&&merr<1.e-8);
 }
 cout<<setprecision(12)<<"PASS cases "<<cases<<" all_orders "<<orders<<" structural "<<feasible<<" chain_cells "<<ident<<" unary_inequalities "<<bound<<" unary_minima "<<slots<<" strict_route_bound "<<strict<<" chain_slot_patterns "<<skips<<" marginal_cells "<<dist<<" max_absolute "<<err<<" max_marginal "<<merr<<"\n";
}
