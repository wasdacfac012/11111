from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'carry.hpp').read_text()
i=s.index('  int idx');j=s.index('  bool clear',i)
s=s[:i]+'''  // For each (r,m), all feasible scan ends are one interval.
  int base[Max][12]{},top[Max][12]{};
  vector<int> layers[Max],labels;
  int idx(int k,int r,int m,int type=0)const{
     if(!m)return k*(n+1)+r;
     assert(m<=w&&r>=m&&k+m>r&&k+m<=top[r][m]);
     return base[r][m]+2*(k+m-r-1)+type;
  }
  Record read(int x)const{
     int v=labels[x],r=v%1024,k=(v>>10)%1024,m=(v>>20)%16,type=v>>24;
     return {k+m,r-m,r,m,!type&&m?k+m-1:r-m-1};
  }
'''+s[j:]
s=s.replace('     tab.assign((n+1)*(n+1)*num,Cell{-1e100,-1,0});','''     labels.clear();labels.resize((n+1)*(n+1));
     for(int k=0;k<=n;++k){
       layers[k].clear();
       for(int r=0;r<=k;++r){
          int x=idx(k,r,0);layers[k].push_back(x);labels[x]=(k<<10)|r;
       }
     }
     for(int m=1;m<=w;m++)for(int r=m;r<n;r++){
        int a=r-m;
        base[r][m]=labels.size();top[r][m]=r;
        for(int t=r+1;t<=n;t++){
           if(t-r>front[a][r]||l[t-1]>t-1-m||!clear(a,r,t-1,t))break;
           top[r][m]=t;int k=t-m;
           for(int type=0;type<2;type++){
              layers[k].push_back(labels.size());
              labels.push_back((type<<24)|(m<<20)|(k<<10)|r);
           }
        }
     }
     tab.assign(labels.size(),Cell{-1e100,-1,0});''')
s=s.replace('        int end=idx(k+1,0,0);\n        for(int x=idx(k,0,0);x<end;x++)', '        for(int x:layers[k])')
(here/'compact.hpp').write_text(s)
