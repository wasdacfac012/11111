from pathlib import Path
s=Path('tilted.cpp').read_text().replace('int version=1;', 'int version=2;')
s=s.replace('      double factor(', '''      double neutral(const Potential& d,int x,int t)const{
         int m=d.l[d.axis[x]],r=d.rank[x];
         if(t<r||n-1-t<m-1-r)return 0;
         return comb[t][r]*comb[n-1-t][m-1-r]/comb[n][m];
      }
      double factor(''')
s=s.replace('adj[h]=gate[x][h+d.rank[x]]/comb[n-1][h+d.rank[x]];', 'adj[h]=gate[x][h+d.rank[x]]/comb[n-1][h+d.rank[x]]/neutral(d,x,h+d.rank[x]);')
s=s.replace('            for(int t=0;t<n;++t)slot[x][t]/=norm;', '''            double zmax=0;
            for(int t=0;t<n;++t){
                double z=neutral(d,x,t);
                if(z>0)slot[x][t]/=norm*z;
                else slot[x][t]=0;
                zmax=max(zmax,slot[x][t]);
            }
            if(zmax>0)for(int t=0;t<n;++t)slot[x][t]/=zmax;''')
Path('ordered.cpp').write_text(s)
s=Path('verify_tilted.cpp').read_text().replace('"tilted.cpp"', '"ordered.cpp"')
s=s.replace('double w=prob*z.gate[x][t]/z.comb[n-1][t];','double w=prob*z.gate[x][t]/z.comb[n-1][t]/z.neutral(d,x,t);')
Path('verify_ordered.cpp').write_text(s)
