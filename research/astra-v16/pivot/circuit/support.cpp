// Union-of-two arc sets. No input-specific choices; all unordered pairs.
#define SELFTEST
#include "../../dual/orbit/orbit.cpp"
using namespace orbit;
using LL=long long;
using I128=__int128_t;
struct Counts {
 LL masks=0,cycles=0,prec=0,calendar=0,feasible=0,raises_pair=0,raises_pool=0;
 LL tangent=0,actual=0; LD best=-1;
 I128 high=0;Seq arg;
};
struct Parent {Seq p,next;Cost c;};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 AstraTextReader reader;if(!reader.load()||!reader.finish())return 3;
 ifstream fin(argv[1]);vector<Parent> all;
 while(true){
   Seq x(n);if(!(fin>>x[0]))break;
   for(int i=1;i<n;i++)if(!(fin>>x[i]))return 4;
   for(int&i:x)--i;
   auto y=read_cost(x);if(y.bill>capB)return 5;
   Seq nx(n+1,n);nx[n]=x[0];
   for(int i=1;i<n;++i)nx[x[i-1]]=x[i];
   all.push_back({x,nx,y});
 }
 if(all.size()<2)return 6;
 sort(all.begin(),all.end(),[](const auto&a,const auto&b){return a.c.value()>b.c.value();});
 const Cost ref=all[0].c;const LD pool=ref.value();if(Q+ref.gain<=0)return 7;
 Counts z;int pairs=0,maxc=0;z.best=pool;z.arg=all[0].p;
 cerr<<setprecision(18);
 for(int ia=0;ia<(int)all.size();ia++)for(int ib=ia+1;ib<(int)all.size();ib++){
    const auto&P=all[ia],&T=all[ib];++pairs;
    int inv[Max],sig[Max],x[Max],rank[Max],tog[Max]={};
    for(int a=0;a<=n;a++)inv[P.next[a]]=a;
    int m=0;
    for(int a=0;a<=n;a++){sig[a]=inv[T.next[a]];m+=sig[a]!=a;x[a]=a;}
    int k=0;int len=0;
    for(int a=0;a<=n;a++)if(!tog[a]&&sig[a]!=a){
       if(k>=25)return 8;
       int r=0;for(int b=a;!tog[b];b=sig[b])tog[b]=1<<k,++r;
       k++;len=max(len,r);
    }
    maxc=max(maxc,k);
    Counts h;
    for(int mask=0;mask<(1<<k);mask++){
       ++h.masks;
       int t=n,r=0;
       while((t=(mask&tog[t])?T.next[t]:P.next[t])!=n){x[r]=t;rank[t]=r++;}
       if(r<n)continue;
       ++h.cycles;
       bool ok=true;
       if(edges)for(int i=0;i<n&&ok;i++)for(int a:pre[i])if(rank[a]>=rank[i]){ok=false;break;}
       if(!ok)continue;
       ++h.prec;
       for(int i=0;i<n;i++)if(rank[i]<Lo[i]||rank[i]>Hi[i]){ok=false;break;}
       if(!ok)continue;
       ++h.calendar;
       Cost c{fixedBill,0,0};I64 out=0;
       for(int i=0;i<n;i++){
          int u=x[i];c.bill+=out*job[u].fee;out+=job[u].tok;
          if(i)c=c+orbit::link(x[i-1],u);
       }
       if(c.bill>capB)continue;
       ++h.feasible;
       if(mask&&mask!=(1<<k)-1){
          LD val=c.value();
          if(val>P.c.value()+1e-13L)h.raises_pair++;
          if(val>pool+1e-13L)h.raises_pool++;
          h.best=max(h.best,val);
          if(val>z.best){z.best=val;z.arg.assign(x,x+n);}
          I128 q=I128(500000)*capB*(c.gain-ref.gain)-I128(Q+ref.gain)*(I128(500000)*(c.bill-ref.bill)+I128(capB)*(c.risk-ref.risk));
          if(q>0)h.tangent++;
          z.high=max(z.high,q);
       }
    }
    assert(h.feasible>=2);
    cerr<<ia+1<<','<<ib+1<<','<<m<<','<<k<<','<<len<<','<<h.masks-2<<','<<h.cycles-2<<','<<h.prec-2<<','<<h.calendar-2<<','<<h.feasible-2<<','<<h.raises_pair<<','<<h.raises_pool<<','<<h.tangent<<','<<P.c.value()<<','<<T.c.value()<<','<<h.best<<'\n';
    z.masks+=h.masks-2;z.cycles+=h.cycles-2;z.prec+=h.prec-2;z.calendar+=h.calendar-2;z.feasible+=h.feasible-2;
    z.raises_pair+=h.raises_pair;z.raises_pool+=h.raises_pool;z.tangent+=h.tangent;
 }
 auto logbound=LD(z.high)/(LD(Q+ref.gain)*500000*capB);
 cout<<setprecision(18)<<all.size()<<','<<pairs<<','<<maxc<<','<<z.masks<<','<<z.cycles<<','<<z.prec<<','<<z.calendar<<','<<z.feasible<<','<<z.raises_pair<<','<<z.raises_pool<<','<<z.tangent<<','<<pool<<','<<z.best<<','<<z.best-pool<<','<<logbound<<','<<pool*expm1l(logbound)<<'\n';
 for(int a:z.arg)cout<<a+1<<' ';cout<<'\n';
}
