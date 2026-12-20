from pathlib import Path
s=Path('smooth.cpp').read_text()
Path('common.cpp').write_text(s.replace('denom(startFlow.out[tail],startFlow.square[tail])','(startFlow.out[tail]*startFlow.out[tail])'))
a=s.index("\n",s.index("rebalance();if(n>=250)"))+1
s=s[:a]+'''       // Invert the row-normalized moments at the root, including
       // the smoothing cell. Its mass is then fixed by rescaling the row.
       for(int i=0;i<=n;++i){
          double S=eps;
          vector<int> ids;
          for(int j=0;j<=n;++j)if(pairmass[i][j]>=minimum){
             ids.push_back(j);S+=pairmass[i][j];
          }else pairmass[i][j]=0;
          auto root=[&](double p,double D){
             return .5*(sqrt(1.+4.*D*p/S)-1.);
          };
          double l=1,r=2;
          for(int it=0;it<30;++it){
             double d=(l+r)*.5,total=root(eps,d);
             for(int j:ids)total+=root(pairmass[i][j],d);
             if(total<1)l=d;else r=d;
          }
          double a=eps/root(eps,r);
          for(int j:ids)pairmass[i][j]=a*root(pairmass[i][j],r);
       }
'''+s[a:]
s=s.replace('if(w<minimum){pairmass[i][j]=0;continue;}','if(w<=0){continue;}')
Path('project.cpp').write_text(s)
