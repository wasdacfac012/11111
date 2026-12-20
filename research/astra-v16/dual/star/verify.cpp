#define main star_driver
#include "star.cpp"
#undef main
using namespace routing::transport;
using namespace routing;
int main(){
 mt19937 g(190155);
 auto s=make_unique<Potential>();auto&d=*s;
 double fact[10]={1};for(int k=1;k<10;++k)fact[k]=k*fact[k-1];
 auto random=[&](){return float(1+g()%21)/22.f;};
 long long all=0,feas=0,centers=0,items=0,claims=0;
 double err=0,norm=0,odds=0;
 for(int rep=0;rep<105;++rep){
    n=2+rep%7;int m=d.m=2+g()%(n-1);
    fill_n(d.l,K,0);d.opt.thermal=.48f;
    double first[K][K]{},p[12][12]{},q[12][12]{};
    for(int i=0;i<n;++i){
       int a=i<m?i:g()%m;
       d.axis[i]=a;d.rank[i]=d.l[a];d.at[a][d.l[a]++]=i;
       for(int j=0;j<n;++j)d.physical[i][j]=i!=j;
    }
    for(int a=0;a<m;++a){
       d.at[a][d.l[a]]=n;
       for(int j=0;j<d.l[a];++j)d.after[d.at[a][j]]=d.at[a][j+1];
    }
    for(int a=0;a<m;++a)for(int b=0;b<a;++b){
       int na=d.l[a],nb=d.l[b];
       for(int i=0;i<=na;++i)for(int j=0;j<=nb;++j)d.grid[i][j]={};
       d.grid[0][0].pa=first[a][b]=random();
       d.grid[0][0].pb=1-d.grid[0][0].pa;
       first[b][a]=1-first[a][b];
       for(int i=0;i<=na;++i)for(int j=0;j<=nb;++j){
          auto&h=d.grid[i][j];
          int x=d.at[a][i],y=d.at[b][j];
          if(i<na){
             h.ra=i+1==na?0:j==nb?1:random();
             if(j<nb)p[x][y]=1-h.ra;
             d.grid[i+1][j].pa+=h.pa*h.ra;
             d.grid[i+1][j].pb+=h.pa*(1-h.ra);
          }
          if(j<nb){
             h.rb=i==na?0:j+1==nb?1:random();
             if(i<na)p[y][x]=h.rb;
             d.grid[i][j+1].pa+=h.pb*h.rb;
             d.grid[i][j+1].pb+=h.pb*(1-h.rb);
          }
       }
       d.saveStar(a,b);
    }
    d.combineStar();
    Seq u(n);iota(u.begin(),u.end(),0);
    do{
       ++all;int cnt[K]{};bool ok=true;
       for(int x:u)if(cnt[d.axis[x]]++!=d.rank[x]){ok=false;break;}
       if(!ok)continue;
       ++feas;
       for(int a=0;a<m;++a){
          ++centers;
          double pr=1;
          for(int b=0;b<m;++b)if(a!=b){
             int last=-1,na=0,nb=0;
             for(int x:u){
                int c=d.axis[x];if(c!=a&&c!=b)continue;
                if(last<0)pr*=c==a?first[a][b]:first[b][a];
                else if(na<d.l[a]&&nb<d.l[b]){
                   int other=d.axis[last]==a?d.at[b][nb]:d.at[a][na];
                   double change=p[last][other];pr*=d.axis[last]!=c?change:1-change;
                }
                ++(c==a?na:nb);last=x;
             }
          }
          int len=0,cur[K]{};
          for(int k=0;k<=n;++k){
              if(k==n||d.axis[u[k]]==a){
                 pr/=fact[len];len=0;
                 for(int j=0;j<m;++j){pr*=fact[cur[j]];cur[j]=0;}
              }else ++len,++cur[d.axis[u[k]]];
          }
          for(int k=0;k<n;++k)if(d.axis[u[k]]==a)q[u[k]][k+1==n?n:u[k+1]]+=pr;
       }
    }while(next_permutation(u.begin(),u.end()));
    for(int i=0;i<n;++i){
       double z=0;for(int j=0;j<=n;++j){++items;z+=q[i][j];err=max(err,abs(q[i][j]-d.star[i][j]));}
       norm=max(norm,abs(z-1));
    }
    for(int i=0;i<8;++i){
       double v[K];for(int j=0;j<m;++j)v[j]=random();
       for(int a=0;a<m;++a){
          double p0=0,p1=0,formula=0;
          for(int j=0;j<m;++j)if(a!=j)formula+=v[j]/(1-v[j]);
          for(int mask=0;mask<(1<<m);++mask)if(!(mask>>a&1)&&__builtin_popcount(mask)<2){
             double w=1;for(int j=0;j<m;++j)if(j!=a)w*=mask>>j&1?v[j]:1-v[j];
             (mask?p1:p0)+=w;
          }
          ++claims;odds=max(odds,abs(p1/p0-formula));
       }
    }
 }
 assert(norm<.0000005&&err<.000005&&odds<1.e-10);
 cout<<"PASS cases 105 n=2..8 permutations "<<all<<" topological "<<feas<<" centered merges "<<centers
     <<" successor cells "<<items<<" worst mass drift "<<norm<<" worst GP gap "<<err<<" odds checks "<<claims<<" worst error "<<odds<<"\n";
}
