"""Generate a joint membership/continuous resource dual model."""
from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'orient.cpp').read_text()
def sub(a,b,c):
 global s
 t=s.index(a);v=s.index(b,t);s=s[:t]+c+s[v:]
s=s.replace('struct EdgeOpt{int j;Msk before,free;double w;};','''int K=44,step,off,sz,hidx;
L gm=M;
double chord=.025,ts=1.;
int TID(int i,int x){return hidx+i*(K+1)+min(K-1,x/step);}
struct Mode{int a,b;double u,v,x,w;};
struct EdgeOpt{int j;Msk before,free;double w;
  routing::Edge ce;
  int a,key;
};
vector<vector<Mode>> options;
double normalized[Max];
''')
s=s.replace('Z(T/M)*mu*smith','Z(T/M)*(mu-gm)*smith').replace('Z(T/M)*mu*abs(a-b)','Z(T/M)*(mu-gm)*abs(a-b)')
s=s.replace('  for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){','''
  off=n+1+4*pairs.size();hidx=off+(n+1)*(n+1);
  dim=hidx+(n+1)*(K+1);
  L sum=0,sum2=0;
  for(int i=0;i<n;i++){
     sum+=job[i].fee;sum2+=job[i].fee*job[i].fee;
     job[i].tok+=4*job[i].fee;
  }
  c.build(0,0,gm,H,K);step=c.step;
  base-=downward(Z(T/M)*gm*(c.C-2*(sum*sum-sum2)),capB);
  vector<int> order;
  for(int i=0;i<n;i++){
     job[i].tok-=4*job[i].fee;
     normalized[i]=double(c.O[i])/c.tot;
     order.push_back(i);
  }
  sort(order.begin(),order.end(),[](int i,int j){return c.O[i]<c.O[j];});
  for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){''')
s=s.replace('out[i].push_back({j,before,free,weight[i][j]/Scale});','''int left=0,right=0;
    if(j==n)left=right=c.tot-c.O[i];
    else if(i!=n){
      int used=0,num=0,d[Max];
      for(int k:order){
        if(before[k])used+=c.O[k];
        else if(free[k])d[num++]=c.O[k];
      }
      left=right=used;
      int fixed=before.count();
      for(int t=0;t<l-fixed;t++)left+=d[t];
      for(int t=0;t<min(num,r-fixed);t++)right+=d[num-1-t];
      if(left>right)continue;
    }
    routing::Edge e{};e.i=i;e.j=j;e.lo=left;e.hi=right;e.price();
    out[i].push_back({j,before,free,weight[i][j]/Scale,e,off+i*(n+1)+j,-1});''')
s=s.replace('  dim=n+1+4*pairs.size();','')
s=s.replace('L c=base;', 'L cons=base;').replace('c-=h[2]+h[3]','cons-=h[2]+h[3]')
sub('  for(int i=0;i<=n;i++)for(auto&e:out[i]){\n    int j=e.j;', 'void select(', '''  VL hp(dim);
  for(int z=hidx;z<hidx+n*(K+1);z++){
      if(!(abs(x[z])<1e4))throw overflow_error("price");
      hp[z]=llround(x[z]*Scale);
      if(abs(hp[z])>1000000000000LL)throw overflow_error("price");
  }
  auto at=[&](int i,int z){
    int t=TID(i,z);L a=z%step;
    return Z(hp[t])*(step-a)+Z(hp[t+1])*a;
  };
  for(int i=0;i<=n;i++)for(auto&e:out[i]){
    int j=e.j;
    if(!(fabs(x[e.a])<1e4))throw overflow_error("moment");
    L beta=llround(x[e.a]*ts*Scale*step/c.tot);
    Z price=Z(weight[i][j]-B[j][i])*step;
    for(int k=0;k<n;k++){
       Z t=Z(A[i][k]+B[j][k])*step+Z(beta)*c.O[k];
       if(e.before[k]||(e.free[k]&&t<0))price-=t;
    }
    const auto &ce=e.ce;
    auto pl=[&](int z)->Z{return Z(at(i,z))-at(j,z+c.O[i])+Z(beta)*z;};
    auto value=[&](int z){return upward(price+pl(z),step)-c.charge(ce.val(z));};
    L best=value(ce.m);
    for(int l=ce.lo;l<=ce.hi;){
       int u=TID(i,l),v=TID(j,l+c.O[i]);
       int r=min(ce.hi,min((l/step+1)*step-1,((l+c.O[i])/step+1)*step-c.O[i]-1));
       L slope=hp[u+1]-hp[u]-hp[v+1]+hp[v]+beta;
       L test=upward(price+pl(slope>=0?r:l),step)-c.charge(ce.val(clamp(ce.m,l,r)));
       if(test>best){
         if(slope==0)best=test;
         else{
           if(abs(slope)>4000000000000LL)throw overflow_error("slope");
           Z fac=Z(T/M)*gm*step,sg=Z(slope)*4*capB;
           int a=l,b=r;
           while(a<b){
              int t=(a+b)/2;L h,k;L v1=c.dZ(t,h),v2=c.dZ(t+ce.d,k);
              if(((Z(ce.b)*h+v1)*k-Z(v2)*h)*fac>=sg*h*k)b=t;else a=t+1;
           }
           best=max(best,value(a));
         }
       }
       l=r+1;
    }
    m.w[i][j]=best;
  }
  m.solve();return m.score+cons;
}
void activate(EdgeOpt&e){
    if(e.key>=0)return;
    e.key=options.size();options.emplace_back();auto&v=options.back();
    auto &w=e.ce;int i=w.i,j=w.j;
    auto add=[&](int z){
      int y=z+c.O[i];
      v.push_back({TID(i,z),TID(j,y),double(z%step)/step,double(y%step)/step,double(z)/c.tot,(w.g-c.charge(w.val(z)))/Scale});
    };
    add(w.lo);
    if(w.lo==w.hi)return;
    add(w.hi);add(w.m);
    for(int z=(w.lo/step+1)*step;z<w.hi;z+=step)add(z);
    for(int z=((w.lo+c.O[i])/step+1)*step-c.O[i];z<w.hi;z+=step)add(z);
}
''')
s=s.replace('   x[i]=m.v[i]/Scale;', '''   for(int t=0;t<(int)out[i].size();t++)if(i==n||out[i][t].j==n){
     if(find(bag[i].begin(),bag[i].end(),t)==bag[i].end())bag[i].push_back(t);
   }
   for(int t:bag[i])activate(out[i][t]);
   x[i]=m.v[i]/Scale;''')
s=s.replace('x[z+d]-mean)*Scale','x[z+d]-mean)*chord*Scale').replace('double off=(e.inv/Scale-p[z]-p[z+1]-p[z+2]-p[z+3])/4;','double off=(e.inv/Scale-chord*(p[z]+p[z+1]+p[z+2]+p[z+3]))/4;').replace('a[i][k]=p[z]+off;b[i][k]=p[z+1]+off;a[k][i]=-p[z+2]-off;b[k][i]=-p[z+3]-off;', 'a[i][k]=chord*p[z]+off;b[i][k]=chord*p[z+1]+off;a[k][i]=-chord*p[z+2]-off;b[k][i]=-chord*p[z+3]-off;')
s=s.replace('double v[Max],t=2./tau;', 'double v[Max],t=8./tau;static double modep[Max][Max],qgrad[Max];')
s=s.replace('int j=e.j;double h=e.w+p[j]-b[j][i];','''int j=e.j;double h=p[j]-b[j][i];
       auto&opts=options[e.key];double best=-1e100,den=0;
       int z0=0;double beta=ts*p[e.a];
       for(auto&w:opts){
         double num=w.w+p[w.a]+w.u*(p[w.a+1]-p[w.a])-p[w.b]-w.v*(p[w.b+1]-p[w.b])+beta*w.x;
         modep[u][z0++]=num;best=max(best,num);
       }
       for(int r=0;r<z0;r++){
         double y=(modep[u][r]-best)/tau;
         den+=modep[u][r]=y<-22?0:exp(y);
       }
       h+=best+tau*log(den);
       for(int r=0;r<z0;r++)modep[u][r]/=den;
       double dbeta=0;''')
s=s.replace('double l=a[i][k]+b[j][k],g0;', 'double l=a[i][k]+b[j][k]+beta*normalized[k],g0;').replace('w*(-l+.25*tau*(1-w))','w*(-l+.0625*tau*(1-w))').replace('derivative[u][k]=g0;', 'derivative[u][k]=g0;dbeta-=g0*normalized[k];').replace('v[u]=h;hi=max(hi,h);','v[u]=h;hi=max(hi,h);qgrad[u]=dbeta;')
s=s.replace('g[j]+=r;db[j][i]-=r;', '''g[j]+=r;db[j][i]-=r;
       auto&e=out[i][bag[i][u]];int z0=0;double dbeta=r*qgrad[u];
       for(auto&w:options[e.key]){
          double z=r*modep[u][z0++];if(!z)continue;
          dbeta+=z*w.x;
          if(i<n){g[w.a]+=z*(1.-w.u);g[w.a+1]+=z*w.u;}
          if(j<n){g[w.b]-=z*(1.-w.v);g[w.b+1]-=z*w.v;}
       }
       g[e.a]+=dbeta*ts;''')
s=s.replace('  return val;\n}', '  for(int k=n+1;k<off;k++)g[k]*=chord;return val;\n}')
s=s.replace('for(double u:{.003,.0006,.00015,.00004})','for(double u:{.004,.001,.00025,.00006})').replace('select(m,6);','select(m,5);').replace('mem.size()>8','mem.size()>5')
s=s.replace('setup();if(dim>175000)','''K=argc>5?stoi(av[5]):40;
 if(K<1||K>220)return 2;
 gm=argc>6?stoll(av[6]):mu;
 if(gm<M||gm>mu)return 2;
 if(argc>7)chord=stod(av[7]);
 if(argc>8)ts=stod(av[8]);
 setup();if(dim>800000)''')
(here/'fuse.cpp').write_text(s)
