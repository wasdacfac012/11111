#define main rank_driver
#include "ordered.cpp"
#undef main
using namespace routing;
using namespace routing::transport;
int main(){
 mt19937 rng(617299);
 auto ptr=make_unique<Potential>();auto&d=*ptr;
 n=Max-1;auto pack=make_unique<Potential::Rank>();auto&z=*pack;
 long long terms=0,tests=0,orders=0;
 double error=0,cdf=0;
 d.opt.thermal=.5f;
 for(int u=0;u<180;++u){
    n=3+u%7;d.m=2+rng()%(n-1);fill_n(d.l,K,0);
    for(int x=0;x<n;++x){
       int a=x<d.m?x:rng()%d.m;
       d.axis[x]=a;d.rank[x]=d.l[a];
       d.at[a][d.l[a]++]=x;
       d.low[x]=rng()%(x+1);d.high[x]=x+rng()%(n-x);
    }
    for(int x=0;x<n;++x){
       for(int b=0;b<d.m;++b)if(b!=d.axis[x]){
          double sum=0;
          for(int j=0;j<=d.l[b];++j){
             int id=d.id(b,j);
             sum+=d.countLaw[x][id]=1+rng()%16;d.mail[x][id]=0;
          }
          for(int j=0;j<=d.l[b];++j)d.countLaw[x][d.id(b,j)]/=sum;
       }
       for(int b=0;b<d.m;++b)if(b!=d.axis[x])for(int j=0;j<=d.l[b];++j){
           int id=d.id(b,j);
           z.p0[x][id]=d.countLaw[x][id];
           z.law[x][id]=z.p0[x][id]*z.factor(d,x,b,j);
       }
       z.source(d,x);
       for(int t=0;t<n;++t)z.gate[x][t]=(t<d.low[x]||t>d.high[x])?0:(1+rng()%16)*.0625f;
       double p[N]{},der[D]{},s=0;int active[K];
       auto enumerate=[&](auto&&go,int b,int t,double prob)->void{
          if(b==d.m){
             ++terms;p[t]+=prob;double w=prob*z.gate[x][t]/z.comb[n-1][t]/z.neutral(d,x,t);s+=w;
             for(int i=0;i<d.m;++i)if(i!=d.axis[x]){
                int id=active[i];der[id]+=w/d.countLaw[x][id];
             }
             return;
          }
          if(b==d.axis[x]){go(go,b+1,t,prob);return;}
          for(int j=0;j<=d.l[b];++j){
             int id=active[b]=d.id(b,j);
             go(go,b+1,t+j,prob*d.countLaw[x][id]*z.factor(d,x,b,j));
          }
       };
       enumerate(enumerate,0,d.rank[x],1.);
       assert(s>0);
       for(int i=0;i<z.len[z.k];++i)cdf=max(cdf,abs(z.prefix[z.k][i]-p[i+d.rank[x]])/(1+p[i+d.rank[x]]));
       z.send(d,x,true);
       for(int b=0;b<d.m;++b)if(b!=d.axis[x])for(int j=0;j<=d.l[b];++j){
           int id=d.id(b,j);
           error=max(error,abs(.25*log(clamp(der[id]/s,.02,15.))-d.mail[x][id]));
           ++tests;
       }
    }
    // Verify the neutral law by evaluating uniform two-chain ranks.
    for(int x=0;x<n;++x){
       int a=d.axis[x],r=d.rank[x],m=d.l[a];
       for(int b=0;b<d.m;++b)if(a!=b)for(int j=0;j<=d.l[b];++j){
          int id=d.id(b,j),l=d.l[b];
          double w=z.comb[j+r][r]*z.comb[m+l-1-r-j][m-1-r]/z.comb[m+l][m];
          z.law[x][id]=w*z.factor(d,x,b,j);
       }
       z.source(d,x);
       double p[N]{},sum=0;
       for(int i=0;i<z.len[z.k];++i)sum+=p[i+r]=z.prefix[z.k][i]/z.comb[n-1][i+r];
       for(int t=r;t<=n-m+r;++t){
          double v=z.comb[t][r]*z.comb[n-1-t][m-1-r]/z.comb[n][m];
          cdf=max(cdf,abs(v-p[t]/sum));
       }
    }
    z.version=2;
    z.solve(d,0);
    for(int b=0;b<d.m;++b){
       double exact[N][10]{},sum=0;int take[K];
       auto enumerate=[&](auto&&go,int k,int low,double prob)->void{
           if(k==d.l[b]){
              ++orders;sum+=prob;
              for(int j=0;j<d.l[b];++j)exact[d.at[b][j]][take[j]]+=prob;
              return;
           }
           int x=d.at[b][k];
           for(int t=max(low,d.low[x]);t<=d.high[x];++t){
              take[k]=t;go(go,k+1,t+1,prob*z.scale[t]*z.slot[x][t]);
           }
       };
       enumerate(enumerate,0,0,1.);
       assert(sum>0);
       for(int j=0;j<d.l[b];++j){
           int x=d.at[b][j];double m=0;for(int t=0;t<n;++t)m+=z.gate[x][t]*z.slot[x][t];
           assert(m>0);for(int t=0;t<n;++t)cdf=max(cdf,abs(z.gate[x][t]*z.slot[x][t]/m-exact[x][t]/sum));
       }
    }
 }
 assert(error<1.e-5&&cdf<1.e-5);
 cout<<"PASS cases 180 n=3..9 count outcomes "<<terms<<" derivative cells "<<tests<<" feasible position sequences "<<orders<<" worst derivative gap "<<error<<" worst probability gap "<<cdf<<"\n";
}
