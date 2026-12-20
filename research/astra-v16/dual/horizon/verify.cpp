#define main horizon_entry
#include "full.cpp"
#undef main
using namespace routing;
using namespace routing::transport;
int main(){
 mt19937 rng(213412);
 long long tests=0,visited=0,dead=0,pairs=0;
 auto work=make_unique<Explore>();
 double worst=0;
 auto draw=[&](){return (int(rng()%201)-100)*.03125f;};
 for(int i=0;i<168;++i){
   n=3+i%7;Q=35000*n;capB=1000000000;invB=1./capB;
   Cover c;c.m=2+rng()%min(7,n-1);
   for(int j=0;j<n;++j){
      int b=j<c.m?j:rng()%c.m;
      c.axis[j]=b;c.idx[j]=c.l[b];c.at[b][c.l[b]++]=j;
      preds[j].reset();succs[j].reset();pre[j].clear();post[j].clear();
      Lo[j]=i%3==0?0:rng()%(j+1);
      Hi[j]=i%3==0?n-1:j+rng()%(n-j);
   }
   for(int a=0;a<c.m;++a)c.at[a][c.l[a]]=n;
   for(int j=0;j<n;++j)for(int k=0;k<j;++k){
      bool same=c.axis[k]==c.axis[j];
      if((same&&c.idx[k]+1==c.idx[j])||(i%3>0&&rng()%11==0)){
         pre[j].push_back(k);post[k].push_back(j);
         preds[j]|=preds[k];preds[j].set(k);
         Lo[j]=max(Lo[j],Lo[k]+1);
      }
   }
   for(int j=n-1;j>=0;--j)for(int k:post[j]){
      succs[j]|=succs[k];succs[j].set(k);Hi[j]=min(Hi[j],Hi[k]-1);
   }
   for(int rev=0;rev<2;++rev){
      auto d0=make_unique<Potential>();auto&d=*d0;d.setup(c,rev);
      auto f0=make_unique<Schedule>();auto& f=*f0;
      f.linear=draw();
      for(int x=0;x<n;++x){
         f.base[x]=draw();
         for(int y=0;y<n;++y){
            f.gain[x][y]=draw();
            if(d.axis[x]!=d.axis[y])f.debit[x][y]=draw();
         }
      }
      f.compile(d);
      work->horizon.init(d,f);
      Options opt;opt.look=.625f;
      auto recur=[&](auto&&self,Cut q,int k)->void{
         if(k+1>=n)return;
         ++visited;
         Explore::State h{};h.q=q;
         for(int a=0;a<K;++a){
            int x=a<d.m?d.at[a][q.p[a]]:n;
            h.heads[a]=x;h.toll[a]=x<n?f.charge(d,q,x):0;
         }
         for(int a=0;a<d.m;++a){
            int x=h.heads[a];if(x==n||!d.allowed(q,x,k))continue;
            ++q.p[a];
            float actual=work->horizon.value(d,f,h,x,k,opt),expect=Bad;
            ++tests;
            for(int b=0;b<d.m;++b){
               int y=d.at[b][q.p[b]];
               if(y==n||!d.allowed(q,y,k+1))continue;
               float u=f.gain[x][y]-f.charge(d,q,y);
               ++q.p[b];
               bool expired=false;
               for(int t=0;t<n;++t)if(q.p[d.axis[t]]<=d.rank[t]&&d.high[t]<k+2)expired=true;
               if(!expired){
                  if(k+2==n)expect=max(expect,u);
                  for(int j=0;j<d.m;++j){
                     int z=d.at[j][q.p[j]];
                     if(z==n||!d.allowed(q,z,k+2))continue;
                     ++pairs;
                     float w=f.gain[y][z]-f.charge(d,q,z)+(k+2)*f.linear;
                     expect=max(expect,u+opt.look*w);
                  }
               }
               --q.p[b];
            }
            if(actual<=Bad/2&&expect<=Bad/2)++dead;
            else {
               if(fabs(actual-expect)>1.e-6){
                  cerr<<"mismatch "<<i<<" rev "<<rev<<" k "<<k<<" x "<<x<<" got "<<actual<<" expect "<<expect<<"\n";abort();
               }
               worst=max(worst,double(abs(actual-expect)));
            }
            self(self,q,k+1);
            --q.p[a];
         }
      };
      recur(recur,Cut{},0);
   }
 }
 cout<<"PASS 168 cases n=3..9 forward and reversed, prefixes "<<visited<<" lookaheads "<<tests<<" no extension "<<dead<<" successors "<<pairs<<" worst error "<<worst<<"\n";
}
