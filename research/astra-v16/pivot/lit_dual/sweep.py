"""Generate the independent sweep variant next to this script. Compile with -I. if writing elsewhere."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
src=(here/'../bridge/bridge.cpp').read_text()
i=src.index(' Row f;f.fill(1);double tv=0;',src.index('double prices('))
j=src.index(' cerr<<"T="',i)
src=src[:i]+''' Row f,occ={};f.fill(1);double tv=0;
 // P(chain head u | updated prefix, unchanged suffix).
 for(int c=0;c<k;c++)occ[ch[c][0]]=1;
 for(int t=0;t<n;t++){
   Row g={},nextOcc={};double s=0,ratio[K];
   fill_n(ratio,k,1.);
   for(int u=0;u<n;u++)s+=f[u]*bw[t][u];
   if(!(s>0))return neg;
   for(int u=0;u<n;u++){
      const double p=f[u]*bw[t][u]/s,b=occ[u]*acceptX[t][u];
      tv+=abs(b-p);
      double h=update?.5*clamp(log((1.e-12+b)/(1.e-12+p)),-4.,4.):0.;
      double r=exp(h);price[t][u]+=T*h;
      ratio[owner[u]]+=b*(1./r-1.);
      nextOcc[u]+=occ[u]-b;
      if(nxt[u]!=n)nextOcc[nxt[u]]+=b/r;
      double q=f[u]*node[t][u]*r;
      if(q>0&&t+1<n)for(int v=0;v<n;v++)g[v]+=q*a[u][v];
   }
   double mx=max(1.e-200,*max_element(g.begin(),g.begin()+n));
   for(int v=0;v<n;v++){
      occ[v]=nextOcc[v]/ratio[owner[v]];
      f[v]=g[v]/mx;
   }
 }
 cerr<<setprecision(15);
'''+src[j:]
out=Path(sys.argv[1]) if len(sys.argv)>1 else here/'sweep.cpp'
out.write_text(src)
