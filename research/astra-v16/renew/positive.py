from pathlib import Path
s=Path('Fast.cpp').read_text()
a=s.index('          ref=avg;')
b=s.index('          for(int j=0;j<n;j++){',a)
s=s[:b]+'''          for(int i=0;i<n;i++)for(int j:loc[i]){
             auto f=a[i*n+j],d=ref[j];
             if(i==j)f=Pair{0.,f.zero};
             avg[j].zero+=rho[i]*(f.zero-d.zero);
             avg[j].one+=rho[i]*(f.one-d.one);
          }
'''+s[b:]
s=s.replace('m.zero-=rho[j]*r.zero;m.one+=rho[j]*(r.zero-r.one);','')
Path('Positive.cpp').write_text(s)
