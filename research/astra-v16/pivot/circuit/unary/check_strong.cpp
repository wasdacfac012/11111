#include "core.hpp"
namespace bridge {
#include "strengthened.inc"
}
using namespace bridge;
namespace q=bridge::conditional;
using D=q::Deltas;using P=q::Progress;
I64 raw[Max][K][10];
int main(int argc,char**argv){
 if(argc>1){
    AstraTextReader in;if(!in.load()||!in.finish()||!cover())return 2;
    prepare();T=8;
    Seq order(n);ifstream f(argv[1]);for(auto &v:order){if(!(f>>v))return 3;--v;}
    if(eval(order).bill>capB)return 4;
    auto time=[](clock_t t){return double(clock()-t)/CLOCKS_PER_SEC;};
    auto t=clock();assert(q::build(false));double convex=time(t);
    t=clock();q::reprice();double neutral=time(t);
    chain();
    double extra=0,shift=0;int count=0;
    t=clock();
    for(int it=0;it<800;it++){
      D z{};P p{};
      for(int i=0;i<n;i++){
         int u=order[i],h=owner[u];
         double x=q::advance(i,p,h,u,z);++p[h];
         if(!it){
            double old=0;
            for(int c=0;c<k;c++)old+=chainV[i+1][ch[c][p[c]]];
            extra+=old-x;count+=old-x>1.e-7;
         }
         shift+=x;
      }
    }
    double ns=time(t)*1e9/(800*n);
    t=clock();assert(q::build(true));double exact=time(t);
    cout<<n<<','<<k<<','<<convex<<','<<neutral<<','<<exact<<','<<ns<<','<<count<<','<<extra/n<<','<<shift<<'\n';
    return 0;
 }
 mt19937_64 rnd(932295);long long cases=0,orders=0,feasible=0,slots=0,valid=0,tighter=0,extra=0,checks=0,cond=0,strict=0;
 double err=0,maxImprovement=0;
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
   for(int u=0;u<n;u++)for(int v=0;v<n;v++)succs[u][v]=preds[v][u];
   T=27;assert(cover());prepare();
   double old[9][9];for(int t=0;t<n;t++)copy_n(unary[t].begin(),n,old[t]);
   assert(q::build(true));double exact[9][9];for(int t=0;t<n;t++)copy_n(unary[t].begin(),n,exact[t]);
   assert(q::build(false));chain();q::reprice();
   auto fee=[&](int i,int j){return job[i].tok*job[j].fee;};
   for(int u=0;u<n;u++){
      for(int c=0;c<k;c++)for(int d=0;d<=len[c];d++){
          I64 a=0;bool ok=true;
          for(int j=0;j<len[c];j++){
             int v=ch[c][j];
             if(v==u&&d!=j)ok=false;
             if((preds[u][v]||Hi[v]<Lo[u])&&j>=d)ok=false;
             if((preds[v][u]||Lo[v]>Hi[u])&&j<d)ok=false;
             I64 x=fee(u,v),y=fee(v,u);
             a+=(j<d?y:x)-min(x,y);
          }
          raw[u][c][d]=ok?a:INF;
      }
      I64 best[9];fill_n(best,n,INF);
      auto rec=[&](auto self,int c,int t,I64 x)->void{
          if(c==k){best[t]=min(best[t],x);return;}
          for(int d=0;d<=len[c];d++)if(raw[u][c][d]<INF)self(self,c+1,t+d,x+raw[u][c][d]);
      };
      rec(rec,0,0,0);
      for(int t=0;t<n;t++)if(best[t]!=INF){
         ++slots;err=max(err,abs(.5*den*best[t]-exact[t][u]));
         assert(old[t][u]<=unary[t][u]+1.e-8&&unary[t][u]<=exact[t][u]+1.e-8);
         tighter+=unary[t][u]>old[t][u]+1.e-8;extra+=exact[t][u]>unary[t][u]+1.e-8;
      }
   }
   Seq p=topo;
   do{
      ++orders;I64 e[9]={};bool ok=true;int rank[9];
      for(int t=0;t<n;t++)rank[p[t]]=t;
      for(int t=0;t<n&&ok;t++){
        int u=p[t];if(t<Lo[u]||t>Hi[u])ok=false;
        for(int v:pre[u])if(rank[v]>t)ok=false;
        for(int j=t+1;j<n;j++){
           int v=p[j];I64 a=fee(u,v),d=a-min(a,fee(v,u));e[u]+=d;e[v]+=d;
        }
      }
      if(!ok)continue;
      ++feasible;P d{};D z{};
      for(int t=0;t<n;t++){
         int u=p[t],h=owner[u];
         assert(exact[t][u]<=e[u]*.5*den+1.e-8);
         double score=q::advance(t,d,h,u,z);d[h]++;
         double target=0,plain=0;
         for(int i=t+1;i<n;i++)target-=price[i][p[i]]+.5*den*e[p[i]];
         for(int c=0;c<k;c++){
            double total=0;
            plain+=chainV[t+1][ch[c][d[c]]];
            for(int i=d[c];i<len[c];i++){
              int v=ch[c][i];
              for(int y=0;y<k;y++){
                 I64 lo=INF,hi=INF;
                 for(int j=0;j<=len[y];j++){
                    lo=min(lo,raw[v][y][j]);if(j>=d[y])hi=min(hi,raw[v][y][j]);
                 }
                 assert(hi<INF);
                 total+=(hi-lo)*.5*den;
              }
            }
            ++checks;err=max(err,abs(total-z[c]));
         }
         assert(score>=target-1.e-7&&score<=plain+1.e-7);
         ++cond;strict+=score<plain-1.e-8;maxImprovement=max(maxImprovement,plain-score);
      }
   }while(next_permutation(p.begin(),p.end()));
 }
 assert(err<1.e-7);
 cout<<setprecision(12)<<"PASS cases "<<cases<<" orders "<<orders<<" structural "<<feasible<<" projection_slots "<<slots<<" hull_strict "<<tighter<<" discrete_strict "<<extra<<" delta_cells "<<checks<<" conditional_values "<<cond<<" upper_strict "<<strict<<" max_absolute_error "<<err<<" max_scalar_difference "<<maxImprovement<<"\n";
}
