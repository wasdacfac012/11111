#include "solve.hpp"
using namespace routing;
using namespace routing::recover;
mt19937 gen(8526101);
long long perms=0,walks=0,queries=0,found=0;
int cases=0;
double err=0;
void check(double a,double b){
  if(b>=Big/2){assert(a>=Big/2);return;}
  err=max(err,abs(a-b));assert(abs(a-b)<1.e-6);
}
void verify(Matching&m,int x){
  auto z=vector<int>(m.B,m.B+m.live);
  sort(z.begin(),z.end());double best[Max];fill_n(best,n+1,Big);
  int pos=find(m.A,m.A+m.live,x)-m.A;
  do{
    double c=0;
    for(int k=0;k<m.live;k++)c+=m.matrix->cost[z[k]][m.A[k]];
    best[z[pos]]=min(best[z[pos]],c);
  }while(next_permutation(z.begin(),z.end()));
  for(int k=0;k<m.live;k++){
    int j=m.B[k];check(m.value+m.loss(x,j),best[j]);queries++;
  }
}
int main(){
 for(int seed=0;seed<350;seed++){
    n=3+gen()%6;Q=0;fixedBill=10000;capB=1;
    for(int i=0;i<=n;i++){
       pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();
       for(int j=0;j<=n;j++)arc[i][j]=i==n||j==n?Link{}:Link{int(gen()%100001),int(gen()%1001)};
    }
    topo.clear();I tx=0;capB=fixedBill;
    for(int i=0;i<n;i++){
       topo.push_back(i);Lo[i]=gen()%2?0:int(gen()%(i+1));Hi[i]=gen()%2?n-1:i+int(gen()%(n-i));
       job[i]={gen()%4?int(gen()%50001):0,1+int(gen()%10000)};
       Q+=gen()%80000+1;
       for(int j=0;j<i;j++)if(gen()%7==0){preds[i]|=preds[j];preds[i].set(j);post[j].push_back(i);pre[i].push_back(j);}
       int h=0;
       for(int j=0;j<i;j++)if(preds[i][j]){succs[j].set(i);h=max(h,Lo[j]+1);}
       Lo[i]=max({h,Lo[i],(int)preds[i].count()});
       capB+=tx*job[i].fee;tx+=job[i].tok;
    }
    for(int i=n-1;i>=0;i--){Hi[i]=min(Hi[i],n-1-int(succs[i].count()));for(int j:post[i])Hi[i]=min(Hi[i],Hi[j]-1);}
    auto d=make_unique<Dual>();d->f.init();d->build(Q+60000.*(n-1),1.+(gen()%5));
    Node root;assert(root.init(*d));cases++;
    root.a.all(n);root.b.all(0);verify(root.a,n);verify(root.b,0);
    Seq p=topo;
    do{
       auto sol=eval(p);perms++;
       if(sol.bill>capB)continue;
       walks++;
       Node r=root;
       double target=10000*(sol.bill/double(capB)+sol.arcs.risk/500000.-sol.arcs.gain/d->H);
       for(int t=0;t<n;t++){
          auto actions=r.scan(*d,t);
          assert(r.optimistic(*d)<=target+1.e-6);
          auto u=find_if(actions.begin(),actions.end(),[&](auto z){return z.i==p[t];});assert(u!=actions.end());
          if(t>0&&(walks%113==1)){verify(r.a,r.last);verify(r.b,t);}
          double old=r.optimistic(*d);r.extend(*d,t,*u);
          check(r.optimistic(*d),old+u->increase);found++;
       }
       assert(r.s.bound==unit*sol.bill);check(r.a.value,0.);
    }while(next_permutation(p.begin(),p.end()));
 }
 cout<<cases<<" cases "<<perms<<" permutations "<<walks<<" legal "<<found<<" transitions "<<queries<<" forced values "<<setprecision(12)<<err<<" max error\n";
}
