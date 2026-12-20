#define CHECK
#include "choices.cpp"
int main(){
 using namespace orbit;
 mt19937_64 rng(77691);
 auto mem=make_unique<Search>();auto&v=*mem;
 int partial=0,supported=0;
 int tests=0,improvements=0,legal=0,hams=0,masks=0;
 for(n=2;n<=11;++n)for(int rep=0;rep<130;rep++){
    ++tests;
    Q=rng()%1000000;capB=1000000000000LL;fixedBill=1+rng()%2000000;flat=rep%4==0;
    Seq p(n),q(n);iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),rng);q=p;shuffle(q.begin(),q.end(),rng);
    int ip[N],iq[N];
    for(int i=0;i<n;i++){
       ip[p[i]]=i;iq[q[i]]=i;
       preds[i].reset();succs[i].reset();
       I64 f=1+rng()%10000;
       job[i]={flat?3*f:I64(rng()%50001),f};
       arc[i][n]=arc[n][i]={};
       for(int j=0;j<n;j++)arc[i][j]={int(rng()%100001),int(rng()%1001)};
    }
    for(int i=0;i<n;i++){
        Lo[i]=rep%3?rng()%(1+min(ip[i],iq[i])):0;
        Hi[i]=rep%3?n-1-rng()%(n-max(ip[i],iq[i])):n-1;
    }
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(iq[p[j]]<iq[p[i]]&&rep%3&&rng()%4==0){
       preds[p[i]].set(p[j]);preds[p[i]]|=preds[p[j]];
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)succs[i][j]=bool(preds[j][i]);
    capB=max(read_cost(p).bill,read_cost(q).bill)+rep%2*500000000LL;
    v.build(p,q,rng);v.answer=p;v.best=read_cost(p);LD best=v.best.value();
    for(int m=0;m<(1<<v.k);m++){
       ++masks;int f[N];for(int i=0;i<v.k;i++)f[i]=m>>i&1;
       Seq x=v.realize(f);if(x.empty())continue;
       ++hams;auto y=read_cost(x);if(y.bill>capB)continue;
       ++legal;best=max(best,y.value());
    }
    mt19937_64 rs(n*1000+rep);
    for(int tt=0;tt<16;++tt){
       int cs[N],allow[N]={},m0=0,m1=0;
       for(int i=0;i<v.k;i++){
         cs[i]=int(rs()%4)-2;if(cs[i]<0)cs[i]=-1;
         if(cs[i]==0)m0|=1<<i;
         if(cs[i]==1)m1|=1<<i;
       }
       bool poss=false;
       for(int m=0;m<(1<<v.k);m++){
          if((m&m0)||(m&m1)!=m1)continue;
          int f[N];for(int i=0;i<v.k;i++)f[i]=m>>i&1;
          if(v.realize(f).empty())continue;
          poss=true;for(int i=0;i<v.k;i++)allow[i]|=1<<f[i];
       }
       ++partial;assert(v.support.run(v,cs)==poss);
       if(poss)for(int i=0;i<v.k;i++){
           int z=v.support.forced[i];
           ++supported;assert((z<0?3:1<<z)==allow[i]);
       }
    }
    improvements+=best>v.best.value();
    v.solve(rng,10000000);
    if(fabsl(v.best.value()-best)>1.e-13){
       cerr<<"fail n "<<n<<" case "<<rep<<" got "<<v.best.value()<<" ref "<<best<<"\n";
       return 2;
    }
 }
 cout<<"PASS n=2..11 cases "<<tests<<" masks "<<masks<<" hamilton "<<hams<<" valid "<<legal<<" improving "<<improvements<<" nodes "<<v.node<<" bound "<<v.bounds<<" structure "<<v.prunes<<" leaves "<<v.leaves<<" partial "<<partial<<" domains "<<supported<<" cutoffs "<<v.fail<<"\n";
}
