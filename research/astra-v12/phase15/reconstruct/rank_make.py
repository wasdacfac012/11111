"""Generate the rank closure variant from the frozen orient.cpp."""
from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'orient.cpp').read_text()
def sub(a,b,c):
 global s
 t=s.index(a);v=s.index(b,t);s=s[:t]+c+s[v:]
s=s.replace('struct EdgeOpt{int j;Msk before,free;double w;};','''int hh(int i,int t){return 2*n+1+i*n+t;}
int uu(int t){return n+1+t;}
int offset;
double chord=0.1,rankscale=1.;
struct EdgeOpt{int j;Msk before,free;double w;int l,r,L;};''')
s=s.replace('out[i].push_back({j,before,free,weight[i][j]/Scale});','''if(i==n)l=r=-1;
    if(j==n)l=r=n-1;
    if(i!=n&&j!=n){
      l=max(l,int(before.count()));r=min(r,n-2-int(after.count()));
      if(l>r)continue;
    }
    out[i].push_back({j,before,free,weight[i][j]/Scale,l,r,i==n?-1:j==n?n-1:int(before.count())});''')
s=s.replace('dim=n+1+4*pairs.size();','offset=hh(n,0);dim=offset+4*pairs.size();').replace('int z=n+1;','int z=offset;').replace('z=n+1;','z=offset;')
s=s.replace('x[z+d]-mean)*Scale','x[z+d]-mean)*chord*Scale')
sub('  for(int i=0;i<=n;i++)for(auto&e:out[i]){\n    int j=e.j;', '  m.solve();return', '''  vector<L>y(offset);
  for(int v=n+1;v<offset;v++){
    if(!(abs(x[v])<1000))throw overflow_error("rank price");
    y[v]=llround(rankscale*x[v]*Scale);
  }
  for(int t=0;t<n;t++)c-=y[uu(t)];
  for(int i=0;i<=n;i++)for(auto&e:out[i]){
    int j=e.j;
    L w=weight[i][j]-B[j][i],sig[Max];int cnt=0;
    for(int k=0;k<n;k++){
       L t=A[i][k]+B[j][k];
       if(e.before[k])w-=t;else if(e.free[k])sig[cnt++]=t;
    }
    sort(sig,sig+cnt);int s=e.L;L best=-inf;
    for(int t=e.l;t<=e.r;t++){
       assert(0<=t-e.L && t-e.L<=cnt);
       for(;s<t;s++)w-=sig[s-e.L];
       L val=w+(i<n?y[hh(i,t)]+y[uu(t)]:0)-(j<n?y[hh(j,t+1)]:0);
       best=max(best,val);
    }
    m.w[i][j]=best;
  }
''')
sub('double objective(', 'L fit(', '''struct FreeVar{double v;int k;bool operator<(const FreeVar&y)const{return v<y.v;}};
struct Temper{double p,c;int t;};
// Smooth rank cost. For rank t choose x in [0,1]^m with sum x=t at
// minimum sum v[k]*x[k] - eps/2*sum x[k](1-x[k]).
// The solution is x[k]=clamp((lambda-v[k])/eps+1/2,0,1).
// Traverse sorted endpoints of the clipped linear functions.
double objective(const VD&p,VD&g){
 double val=0;g.assign(dim,0);
 memset(da,0,sizeof(da));memset(db,0,sizeof(db));
 int z=offset;
 for(auto e:pairs){
    int i=e.i,k=e.k;
    double off=(e.inv/Scale-chord*(p[z]+p[z+1]+p[z+2]+p[z+3]))/4;
    a[i][k]=chord*p[z]+off;b[i][k]=chord*p[z+1]+off;a[k][i]=-chord*p[z+2]-off;b[k][i]=-chord*p[z+3]-off;
    val+=a[k][i]+b[k][i];da[k][i]=db[k][i]=1;z+=4;
 }
 double eps=tau/32.;
 for(int i=0;i<=n;i++){
    static float derivative[Max][Max];
    static double entry[Max][Max];
    double hi=-1e100,den=0,v[Max];int count=bag[i].size();assert(count);
    for(int u=0;u<count;u++){
      auto&e=out[i][bag[i][u]];int j=e.j;
      double base=e.w+p[j]-b[j][i];
      int m=0;FreeVar var[Max];
      for(int k=0;k<n;k++){
         double c=a[i][k]+b[j][k];
         if(e.free[k])var[m++]={c,k};
         else{derivative[u][k]=e.before[k];if(e.before[k])base-=c;}
      }
      sort(var,var+m);
      double bound=-1e99;
      int l=0,r=0;
      double s=0,ss=0,done=0;
      Temper w[Max];int cnt=0;
      for(int t=e.l;t<=e.r;t++){
         int c=t-e.L;double lambda=0;
         assert(0<=c&&c<=m);
         while(1){
             double next1=r<m?var[r].v-eps*.5:1e100;
             double next2=l<m?var[l].v+eps*.5:1e100;
             if(l==r&&l==c){lambda=l?var[l-1].v+eps*.5:next1;break;}
             if(r>l){
                lambda=(s+eps*(c-(r+l)*.5))/(r-l);
                if(lambda<=min(next1,next2))break;
             }
             if(next1<=next2){
                 assert(r<m);double d=var[r++].v;s+=d;ss+=d*d;
             }else{
                 assert(l<r);double d=var[l++].v;s-=d;ss-=d*d;done+=d;
                 if(l==r)s=ss=0;
             }
         }
         double cost=done;
         if(r>l){
           double h=lambda+eps*.5;
           cost+=lambda*(c-l)-.5/eps*((r-l)*h*h-2*h*s+ss);
         }
         double num=base-cost+rankscale*((i<n?p[hh(i,t)]+p[uu(t)]:0.)-(j<n?p[hh(j,t+1)]:0.));
         w[cnt++]={num,lambda,t};bound=max(bound,num);
      }
      double den0=0;
      for(int u0=0;u0<cnt;u0++){double t=(w[u0].p-bound)/tau;den0+=w[u0].p=t<-24?0:exp(t);}
      for(int a=0;a<cnt;a++)entry[u][a]=(w[a].p/=den0);
      v[u]=bound+tau*log(den0);hi=max(hi,v[u]);
      // Sum x[k] over all ranks, using two moving cursors.
      int lo=0,hi2=0;double mass=1,slope=0,ls=0;
      for(int t=0;t<m;t++){
        double q=var[t].v;
        while(hi2<cnt&&w[hi2].c<=q+.5*eps){
           slope+=w[hi2].p;ls+=w[hi2].c*w[hi2].p;mass-=w[hi2].p;hi2++;
        }
        while(lo<hi2&&w[lo].c<=q-.5*eps){
           slope-=w[lo].p;ls-=w[lo].c*w[lo].p;lo++;
        }
        derivative[u][var[t].k]=clamp(mass+(.5-q/eps)*slope+ls/eps,0.,1.);
      }
    }
    for(int u=0;u<count;u++){double t=(v[u]-hi)/tau;den+=v[u]=t<-24?0:exp(t);}
    val+=hi+tau*log(den);
    for(int u=0;u<count;u++)if(v[u]){
      auto&e=out[i][bag[i][u]];
      double r=v[u]/den;int j=e.j;
      g[j]+=r;db[j][i]-=r;
      for(int k=0;k<n;k++){
         double y=r*derivative[u][k];da[i][k]-=y;db[j][k]-=y;
      }
      for(int t=e.l;t<=e.r;t++){
         double y=rankscale*r*entry[u][t-e.l];
         if(i<n){g[hh(i,t)]+=y;g[uu(t)]+=y;}
         if(j<n)g[hh(j,t+1)]-=y;
      }
    }
 }
 for(int i=0;i<=n;i++)val-=p[i],g[i]-=1;
 for(int t=0;t<n;t++)val-=p[uu(t)]*rankscale,g[uu(t)]-=rankscale;
 z=offset;
 for(auto e:pairs){
    int i=e.i,k=e.k;
    double avg=(da[i][k]+db[i][k]-da[k][i]-db[k][i])/4;
    g[z++]=chord*(da[i][k]-avg);g[z++]=chord*(db[i][k]-avg);g[z++]=chord*(-da[k][i]-avg);g[z++]=chord*(-db[k][i]-avg);
 }
 return val;
}
''')
s=s.replace('dim>175000','dim>760000').replace('x.assign(dim,0);','x.assign(dim,0);if(argc>5)chord=stod(av[5]);if(argc>6)rankscale=stod(av[6]);').replace('select(m,6);','select(m,4);').replace('mem.size()>8','mem.size()>5')
(here/'rank.cpp').write_text(s)
