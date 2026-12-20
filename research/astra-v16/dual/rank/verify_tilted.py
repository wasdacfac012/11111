from pathlib import Path
s=Path('verify.cpp').read_text().replace('"rank.cpp"','"tilted.cpp"').replace('auto pack=','n=Max-1;auto pack=')
s=s.replace('       z.source(d,x);','''       for(int b=0;b<d.m;++b)if(b!=d.axis[x])for(int j=0;j<=d.l[b];++j){
           int id=d.id(b,j);
           z.p0[x][id]=d.countLaw[x][id];
           z.law[x][id]=z.p0[x][id]*z.factor(d,x,b,j);
       }
       z.source(d,x);''')
s=s.replace('double w=prob*z.gate[x][t];','double w=prob*z.gate[x][t]/z.comb[n-1][t];')
s=s.replace('prob*d.countLaw[x][id]','prob*d.countLaw[x][id]*z.factor(d,x,b,j)')
s=s.replace('abs(z.prefix[z.k][i]-p[i+d.rank[x]])','abs(z.prefix[z.k][i]-p[i+d.rank[x]])/(1+p[i+d.rank[x]])')
s=s.replace('    z.version=2;', '''    // Verify the neutral law by evaluating uniform two-chain ranks.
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
    z.version=2;''')
Path('verify_tilted.cpp').write_text(s)
