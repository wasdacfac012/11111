from pathlib import Path
s=Path('flat.cpp').read_text().replace('struct E {int i,j; double w;};','struct E {int i,j; double w,p;};')
i=s.index('    for(auto [i,j]:cand)q');j=s.index('    for(int r=1;',i)
s=s[:i]+'''    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)q[i][j]=w[i][j]/Scale;
'''+s[j:]
i=s.index('        auto a=C[t]');j=s.index('    for(int i=0;i<n;i++){',i)
s=s[:i]+'''        auto a=C[t],z=F[t];
        fill_n(z,n,-1.e40);
        if(!t){for(int i:active[t])if(allowed[n][i])z[i]=q[n][i]+b[t][i];}
        else{
           fill_n(a,n,0.);auto f=F[t-1];
           for(auto&e:pairs[t]){
               e.p=f[e.i]+e.w;z[e.j]=max(z[e.j],e.p);
           }
           for(auto&e:pairs[t]){
               double u=(e.p-z[e.j])/tempo;
               a[e.j]+=e.p=(u>=-28?exp(u):0.);
           }
           for(int i:active[t])if(a[i]>0)z[i]+=b[t][i]+tempo*log(a[i]);
        }
    }
    double m=-1e40;
    for(int i:active[n-1])if(allowed[i][n])m=max(m,F[n-1][i]+q[i][n]);
    double f=0;
    for(int i:active[n-1])f+=P[n-1][i]=allowed[i][n]?exp((F[n-1][i]+q[i][n]-m)/tempo):0;
    if(!(f>1e-250))return 1e100;
    ans+=m+tempo*log(f);for(int i:active[n-1])P[n-1][i]/=f;
    double r[Max];
    for(int t=n-1;t>0;t--){
       for(int j:active[t])r[j]=C[t][j]>1e-250?P[t][j]/C[t][j]:0;
       auto z=P[t-1];fill_n(z,n,0.);
       for(const auto&e:pairs[t])z[e.i]+=e.p*r[e.j];
    }
'''+s[j:]
s=s.replace('tempo=t;','tempo=t;')
Path('flatlog.cpp').write_text(s)
