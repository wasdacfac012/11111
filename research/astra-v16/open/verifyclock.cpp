#define main clock_program_main
#include "clock.cpp"
#undef main
int main(){
 using namespace slots;
 auto m=make_unique<Wave>();mt19937 g(21071);long long calls=0,paths=0;double maxerr=0.,maxedge=0.;
 for(int test=0;test<120;test++){
    n=3+test%3;Q=50000;fixedBill=100;invB=1./(capB=10000000000LL);
    for(int i=0;i<n;i++){
      Lo[i]=0;Hi[i]=n-1;job[i]={int(5000+g()%18000),int(1000+g()%5000)};
      for(int j=0;j<n;j++)arc[i][j]={i==j?0:int(10000+g()%35000),int(g()%1000)};
    }
    m->init(false);m->eta=1.;m->tau=19000.;m->cutoff=sec()+2.;m->memory=0;m->matrix();
    for(int i=0;i<n;i++)m->price[i]=int(g()%40000)-20000;
    m->pairPrior();if(!m->initClock(n-1))abort();
    double obj=m->clockPass(true);
    long double total=0,occ[10]={},edge[10][10]={};int p[20]={};
    auto rec=[&](auto&&self,int depth,int t,int i,long double density)->void{
       ++calls;p[depth]=i;
       density*=expl(m->dualclock[i]+m->yclock[t*n+i]);t+=m->span[i];
       if(t>m->Tclock)return;
       if(t==m->Tclock){
         ++paths;total+=density;
         int x=n;
         for(int k=0;k<=depth;k++)occ[p[k]]+=density,edge[x][p[k]]+=density,x=p[k];
         edge[x][n]+=density;return;
       }
       for(int a=m->offset[i];a<m->offset[i+1];a++){
         auto e=m->arcs[a];if(depth&&e.j==p[depth-1])continue;
         self(self,depth+1,t,e.j,density*e.w);
       }
    };
    for(int i=0;i<n;i++)rec(rec,0,0,i,1.L);
    maxerr=max(maxerr,abs(obj-double(logl(total)-accumulate(m->dualclock.begin(),m->dualclock.end(),0.))));
    for(int i=0;i<n;i++)maxerr=max(maxerr,abs(double(occ[i]/total)-m->occ[i]));
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)maxedge=max(maxedge,abs(double(edge[i][j]/total)-m->shadow[i][j]));
 }
 cout<<setprecision(12)<<"cases=120 calls="<<calls<<" paths="<<paths<<" max_absolute_error="<<maxerr<<" max_arc_absolute_error="<<maxedge<<endl;
 assert(maxerr<1.e-7&&maxedge<1.e-5);
}
