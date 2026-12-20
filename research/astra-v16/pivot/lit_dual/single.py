"""Generate variants retaining only the path entropy, or sharing one temperature."""
from pathlib import Path
root=Path(__file__).resolve().parent
s=(root/'sweep.cpp').read_text()
i=s.index('   chainV[t][u]=plusT');j=s.index(' double z=0;',i)
z=s[:i]+'''   chainV[t][u]=max(x,chainV[t+1][u]);
 }
'''+s[j:]
i=z.index(' Row f,occ={};');j=z.index('return z;',i)
z=z[:i]+''' if(update){
   Row A,F;F.fill(neg);
   double done[K];fill_n(done,k,neg);
   for(int c=0;c<k;c++)F[ch[c][0]]=0;
   for(int t=0;t<n;t++){
     double skip[K],old[K];
     copy_n(done,k,skip);copy_n(done,k,old);
     for(int u=0;u<n;u++){
        int c=owner[u];
        skip[c]=max(skip[c],F[u]+chainV[t+1][u]);
        A[u]=(Lo[u]<=t&&t<=Hi[u])?F[u]-price[t][u]-unary[t][u]+chainV[t+1][nxt[u]]:neg;
        old[c]=max({old[c],skip[c],A[u]});
     }
     Row next=F;
     for(int u=0;u<n;u++)if(t>=Lo[u]&&t<=Hi[u]){
        int c=owner[u];double r=max(skip[c],old[c]-4*T);
        price[t][u]+=max(-4*T,A[u]-r);
        double gain=F[u]-price[t][u]-unary[t][u];
        if(nxt[u]==n)done[c]=max(done[c],gain);
        else next[nxt[u]]=max(next[nxt[u]],gain);
     }
     F=next;
   }
 }
 cerr<<setprecision(15)<<"T="<<T<<" relax="<<z<<" elapsed="<<sec()<<"\\n";'''+z[j:]
(root/'single.cpp').write_text(z)
s=s.replace('double cost[N][K][Max],H,T,den;', 'double cost[N][K][Max],H,T,den,U;')
s=s.replace('y<x-38*T?x:x+T*log1p(exp((y-x)/T))','y<x-38*U?x:x+U*log1p(exp((y-x)/U))')
s=s.replace('exp((x-chainV[t][u])/T)','exp((x-chainV[t][u])/U)')
s=s.replace('update?.5*clamp','update?U/(T+U)*clamp').replace('double r=exp(h);','double r=exp(h),c=exp(-T*h/U);').replace('b*(1./r-1.)','b*(c-1.)').replace('+=b/r;','+=b*c;')
s=s.replace(' T=8;', ''' T=4;
#ifdef LOCAL_COVER
 U=4;
#else
 U=4./k;
#endif''')
s=s.replace(' Row f,occ={};',' double done[K]={};Row f,occ={};').replace('fill_n(ratio,k,1.);','copy_n(done,k,ratio);')
s=s.replace('ratio[owner[u]]+=b*(c-1.);','ratio[owner[u]]+=occ[u]-b+b*c;')
s=s.replace('if(nxt[u]!=n)nextOcc[nxt[u]]+=b*c;', 'if(nxt[u]!=n)nextOcc[nxt[u]]+=b*c;else done[owner[u]]+=b*c;')
s=s.replace('   double mx=max(1.e-200,','   for(int j=0;j<k;j++)done[j]/=ratio[j];\n   double mx=max(1.e-200,')
(root/'fraction.cpp').write_text(s)
