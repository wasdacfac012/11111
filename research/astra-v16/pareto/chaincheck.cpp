#define main chain_solver
#include <chain.cpp>
#undef main
using namespace fused_part3;
using namespace fused_part3::routing;
using namespace fused_part3::routing::transport;
long long total=0,steps=0,evals=0;
mt19937 gen(89172041);
int main(){
   for(int tc=0;tc<55;tc++){
      auto model=make_unique<Potential>();auto &d=*model;
      n=tc==54?500:3+gen()%45;d.m=tc==54?16:min(n,int(2+gen()%15));
      for(int i=0;i<n;i++){
         int a=d.axis[i]=i%d.m;
         d.rank[i]=d.l[a]++;d.at[a][d.rank[i]]=i;
         for(int y=0;y<n;y++)if(y!=i&&gen()%n<4)d.projected[i][y]=.001f*(1+gen()%670);
      }
      for(int a=0;a<d.m;a++)d.at[a][d.l[a]]=n;
      auto cm=make_unique<ChainMatch>();auto &r=*cm;
      r.build(d);
      auto sched=make_unique<Schedule>();auto &f=*sched;
      r.project(d,f);
      vector<tuple<int,int,double>> simplified;
      for(int h=0;h<=2*n+1;h++){
         auto &g=r.T.groups[h];if(g.size()<2)continue;
         int c=r.T.component[h],k=int(g.size());
         for(int x:g)for(int y:g)if(x<y){
             double z=0;
             for(int mask=0;mask<(1<<k);mask++){
                ++evals;
                z+=(bool(mask&r.T.id[x])!=bool(mask&r.T.id[y])?-1.:1.)*r.at(c,mask);
             }
             simplified.emplace_back(x%(n+1),y%(n+1),2*z/(1<<k));
         }
      }
      auto exact=[&](Cut p){
         vector<int> bits(r.T.nc);
         for(int x=0;x<n;x++)if(p.p[d.axis[x]]>d.rank[x])for(int v:{x,n+1+x})bits[r.T.component[v]]|=r.T.id[v];
         double sum=0;for(int c=0;c<r.T.nc;c++)sum+=r.at(c,bits[c]);return sum;
      };
      auto approx=[&](Cut p){
         double sum=0;
         for(auto [x,y,w]:simplified)if((p.p[d.axis[x]]>d.rank[x])!=(p.p[d.axis[y]]>d.rank[y]))sum-=w;
         return sum;
      };
      for(int trial=0;trial<(n==500?2:35);trial++){
         Cut q;double a=0,b=0;
         for(int k=0;k<n;k++){
             int j=gen()%d.m;while(q.p[j]>=d.l[j])j=(j+1)%d.m;
             int x=d.at[j][q.p[j]];
             a+=r.change(q,x);b-=f.charge(d,q,x);++q.p[j];
             ++steps;
             if(fabs(a-exact(q))>1.e-4||fabs(b-approx(q))>1.e-4)abort();
         }
         if(fabs(a)>1.e-4||fabs(b)>1.e-4)abort();++total;
      }
   }
   cout<<"{\"cases\":55,\"chains\":"<<total<<",\"steps\":"<<steps<<",\"pair_summands\":"<<evals<<"}\n";
}
