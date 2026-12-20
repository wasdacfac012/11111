#include "reader.hpp"
#include "ticket.hpp"
// Adjacency assignment with degree constraints, then deadline-safe
// extraction and exact scalar optimization on independent calendars.
using namespace routing;
struct Guide {
  double H,price[Max],cost[Max][Max];
  I64 delta[Max][Max];
  int match[Max];
  void fit(){
    H=max(1,Q+73000*(n-1));
    Seq order=topo;
    sort(order.begin(),order.end(),[](int x,int y){return job[x].tok*job[y].fee<job[y].tok*job[x].fee;});
    I64 minCost=fixedBill;
    vector<Load> a(n+1);
    for(int t=0;t<n;t++){
      a[t+1]=a[t]+job[order[t]];
      minCost+=a[t].tok*job[order[t]].fee;
    }
    auto lower=[&](Load item)->I64{
      int z=lower_bound(order.begin(),order.end(),item,[](int x,Load y){return job[x].tok*y.fee<y.tok*job[x].fee;})-order.begin();
      return a[z].tok*item.fee+item.tok*(a[n].fee-a[z].fee);
    };
    I64 base[Max];
    for(int i=0;i<n;i++)base[i]=lower(job[i])-job[i].tok*job[i].fee;
    double mu=minCost>capB*.996?10.:1.;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      if(i==j){cost[i][j]=1.e13;continue;}
      if(i==n||j==n){cost[i][j]=(i==n?Lo[j]>0:Hi[i]<n-1)?1.e13:0.;continue;}
      delta[i][j]=max<I64>(0,job[i].tok*job[j].fee-job[j].tok*job[i].fee);
      if(Lo[i]>=Hi[j]||Hi[i]+1<Lo[j]||preds[i][j]||(succs[i]&preds[j]).any()){
        cost[i][j]=1.e13;continue;
      }
      Load p=job[i]+job[j];
      I64 change=lower(p)-base[i]-base[j]+2*min(job[i].tok*job[j].fee,job[j].tok*job[i].fee);
      change-=min(job[i].tok*p.fee,p.tok*job[i].fee)+min(job[j].tok*p.fee,p.tok*job[j].fee);
      change+=delta[i][j];
      cost[i][j]=-arc[i][j].gain+H*arc[i][j].risk/500000.+change*H*mu*invB*.35;
    }
    vector<double> u(n+1),v(n+2),w(n+1);vector<int> owner(n+2,-1),via(n+1);
    for(int head=0;head<=n;head++){
       owner[n+1]=head;int c=n+1;
       fill(w.begin(),w.end(),1.e49);bitset<Max> seen;
       do{
         if(c<=n)seen[c]=1;
         double d=1.e50;int r=owner[c],j=-1;
         for(int t=0;t<=n;t++)if(!seen[t]){
           double x=cost[r][t]-u[r]-v[t];
           if(x<w[t]){w[t]=x;via[t]=c;}
           if(w[t]<d){d=w[t];j=t;}
         }
         u[head]+=d;
         for(int t=0;t<=n;t++)if(seen[t])u[owner[t]]+=d,v[t]-=d;else w[t]-=d;
         c=j;
       }while(owner[c]!=-1);
       while(c!=n+1){owner[c]=owner[via[c]];c=via[c];}
    }
    for(int c=0;c<=n;c++){match[owner[c]]=c;price[c]=v[c];}
  }
  Seq extract(double mu,double bias){
    int last=n;Seq p;I64 regret[Max]{};
    bitset<Max> visited;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)regret[i]+=delta[i][j];
    for(int t=0;t<n;t++){
      int ends[Max]{};
      for(int i=0;i<n;i++)if(!visited[i])ends[Hi[i]]++;
      int d=t,count=0;
      for(;d<n;d++){count+=ends[d];if(count>=d-t+1)break;}
      int chosen=-1;double best=1.e60;
      for(int i=0;i<n;i++)if(!visited[i]&&Lo[i]<=t&&Hi[i]<=d&&(preds[i]&~visited).none()){
        double h=mu*regret[i]*invB*H+cost[last][i]-bias*price[i]-13000.*(match[last]==i);
        if(h<best){best=h;chosen=i;}
      }
      if(chosen<0)return {};
      p.push_back(chosen);visited[chosen]=1;last=chosen;
      for(int i=0;i<n;i++)regret[i]-=delta[i][chosen];
    }
    return p;
  }
};
#ifndef PROJECT_CORE
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 double until=argc>1?min(4.02,atof(argv[1])):4.02;
 auto g=make_unique<Guide>();g->fit();
 Seq ans;Sol best;
 auto take=[&](const Seq&p){
   auto v=eval(p);
   if(v.bill<=capB&&(best.bill>capB||ticket::Solver::value(v)>ticket::Solver::value(best))){
      ans=p;best=v;
   }
 };
 for(double mu:{.25,.70,1.50,3.,12.,100.,10000.})for(double b:{.4,1.})take(g->extract(mu,b));
 if(ans.empty())return 3;
 int seed=argc>2?atoi(argv[2]):15076213;
 ticket::Solver s(seed,until);s.bidding=true;
 take(s.run(ans,true));
 for(auto i:ans)cout<<i+1<<' ';
 cout<<'\n';cerr<<"sweeps="<<s.count<<" wins="<<s.success<<" wall="<<sec()<<"\n";
}

#endif
