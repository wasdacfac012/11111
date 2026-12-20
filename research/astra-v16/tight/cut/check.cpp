// Compile with assertions enabled. Enumerates all orders for each generated graph.
#include "model.hpp"
#include "positions.hpp"
#ifdef STEPS
#include "directions.hpp"
#endif
Model m;
int main(int argc,char**argv){
 mt19937 rng(915032);
 long long tried=0,legal=0,tight=0,nz=0,qcount=0,strict=0,removed=0,prior=0;
 for(int t=0;t<(argc>1?atoi(argv[1]):180);++t){
    m.~Model();new (&m)Model{};
    n=2+t%7;
    fixedBill=100000;Q=50000*n;capB=50000000;invB=1./capB;
    for(int i=0;i<n;++i){pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();}
    for(int i=0;i<n;i++){
       Lo[i]=t%3?0:rng()%(i+1);Hi[i]=t%3?n-1:i+rng()%(n-i);
       job[i]={t%4?int(rng()%50):0,int(rng()%30+1)};
       for(int j=0;j<i;j++)if(int(rng()%100)<t%55){
          pre[i].push_back(j);post[j].push_back(i);preds[i].set(j);preds[i]|=preds[j];
          Lo[i]=max(Lo[i],Lo[j]+1);
       }
       for(int j=0;j<n;++j)arc[i][j]={int(rng()%80000),int(rng()%400)};
       arc[n][i]=arc[i][n]={};
    }
    for(int i=n-1;i>=0;i--)for(int j:post[i]){
       Hi[i]=min(Hi[i],Hi[j]-1);succs[i].set(j);succs[i]|=succs[j];
    }
    topo.resize(n);iota(topo.begin(),topo.end(),0);
    m.init(true);
    if(m.prices.size())++nz;
    m.learn(100000*n,1.,2);slots.init(m,n+1);
    #ifdef STEPS
    static Travel backupArc,backupTime;backupArc=road;backupTime=timetable;
#endif
    auto ex=make_unique<L[][Max]>(n+1);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
       L v=ex[i][j]=m.lower(i,j,true);assert(v>=m.floorQ[i][j]);
       if(v==INF&&m.floorQ[i][j]!=INF)++removed;
       if(v<INF&&v>m.floorQ[i][j])++strict;
       if(v<INF)++qcount;
    }
    Seq p=topo;L low=INF;
    do{
       ++tried;auto s=eval(p);if(s.bill==INF)continue;++legal;low=min(low,s.bill);
       L a=m.base4,b=m.minBill,d=0,z=0,f=0;double residual=0,split=0,raw=0,bound=-1e26;
       Shipment f0[2],g[2];
       for(int t=0;t<=n;++t){
          int i=t?p[t-1]:n,j=t<n?p[t]:n;
          L q=d*(m.Y[i]+m.Y[j])+z*(m.D[i]+m.D[j]);
          assert(q>=ex[i][j]);a+=q;
          double r=m.cost[i][j]-m.u[i]-m.v[j];
          assert(r>=-1e-5);
          double e=r+m.alpha*(q-m.floorQ[i][j]);
          if(i<n)assert(e+1e-5>=slots.leaving[i][t-1]);
          if(j<n)assert(e+1e-5>=slots.entering[j][t]);
          residual+=e;
          double inc=e-slots.a[i]-slots.b[j];raw+=inc;
          if(j<n){
             raw-=slots.phi[j]+slots.clock[t];
             Shipment &a=f0[t&1],&b=g[t&1],&aa=f0[1-(t&1)],&bb=g[1-(t&1)];
             a.prepare(road,i);b.prepare(timetable,timetable.root[t]);
             aa.extend(a,road,road.root[j],i);bb.extend(b,timetable,j,timetable.root[t]);
             double here=raw+aa.total+bb.total+.5*slots.leaving[j][t];
             bound=max(bound,here);
             if(t+1<n){
                int x=p[t+1]; L z2=z+m.E[j]-ScaleF*job[j].fee,d2=d+m.D[j];
                L q2=d2*(m.Y[j]+m.Y[x])+z2*(m.D[j]+m.D[x]);
                int ap=a.delta(road,road.root[x],i)-a.delta(road,j,i);
                int pp=b.delta(timetable,x,timetable.root[t])-b.delta(timetable,timetable.root[t+1],timetable.root[t]);
                double ext=m.cost[j][x]-m.u[j]-m.v[x]+m.alpha*(q2-m.floorQ[j][x])-slots.a[j]-slots.b[x]-slots.phi[x]-slots.clock[t+1];
                bound=max(bound,raw+aa.total+bb.total+ap+pp+ext+.5*slots.leaving[x][t+1]);
             }
          }
          double z0=0;
          if(i<n)z0+=.5*slots.leaving[i][t-1];
          if(j<n)z0+=.5*slots.entering[j][t];
          assert(e+1e-5>=z0+slots.contact[i][j]);
          if(j<n)split+=slots.phi[j]+slots.clock[t]+slots.ell[j][t];
          if(j<n){
             d+=m.D[j];z+=m.E[j]-ScaleF*job[j].fee;f+=m.E[j];
             assert(f>=m.mandatory[j]);b+=m.D[j]*(f-m.mandatory[j]);
             for(int h=t+1;h<n;h++)b+=m.inv[j][p[h]];
          }
       }
       #ifdef STEPS
       if(legal%53==1){sweep(m,p,raw,false);sweep(m,p,raw,true);}
       if(legal%53==1){road=backupArc;timetable=backupTime;}
#endif
       assert(raw+1e-4>=bound);assert(residual+1e-5>=split);assert(a==4*ScaleF*s.bill&&b==ScaleF*s.bill&&f==0);
    }while(next_permutation(p.begin(),p.end()));
    assert(low<INF&&low*ScaleF>=m.minBill);
    if(low*ScaleF==m.minBill)tight++;
    L original=fixedBill;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       original+=preds[i][j]?job[j].tok*job[i].fee:min(job[j].tok*job[i].fee,job[i].tok*job[j].fee);
    }
    if(original*ScaleF<m.minBill)prior++;
 }
 #ifdef STEPS
 cout<<"oriented_routes "<<dynamicOrders<<" dynamic_prefixes "<<dynamicNodes<<"\n";
#endif
 cout<<"orders "<<tried<<" legal "<<legal<<" nonzero_flow "<<nz<<" exact_bill_bound "<<tight<<" above_forced_pair "<<prior<<" projected_arcs "<<qcount<<" strengthened "<<strict<<" eliminated "<<removed<<" violations 0\n";
}
