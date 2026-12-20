from pathlib import Path
s=Path('rank.cpp').read_text()
a=s.index('   struct Rank{')
b=s.index('   void finishStats()',a)
r=s[a:b].replace('float','double').replace('1.f','1.').replace(',0.f',',0.').replace('1.e-25f','1.e-290').replace('1.e-24f','1.e-60').replace('1.e-30f','1.e-60').replace('1.e-20f','1.e-40').replace('1.e-4f','1.e-4').replace('1.e4f','1.e4').replace('.1f,10.f','.1,10.').replace('.02f,15.f','.02,15.')
r=r.replace('      int version=1;', '''      int version=1;
      double comb[N][N]{},p0[N][D]{},law[N][D]{};
      Rank(){
         comb[0][0]=1;
         for(int i=1;i<=n;++i){
            comb[i][0]=1;
            for(int j=1;j<=i;++j)comb[i][j]=comb[i-1][j-1]+comb[i-1][j];
         }
      }
      double factor(const Potential& d,int x,int b,int j)const{
         return comb[d.l[d.axis[x]]+d.l[b]-1][d.rank[x]+j];
      }''')
r=r.replace('d.countLaw[x][d.id(a,j)]','law[x][d.id(a,j)]')
r=r.replace('auto cc=d.countLaw[x];','auto cc=law[x];')
r=r.replace('copy_n(gate[x]+d.rank[x],len[k],adj);','for(int h=0;h<len[k];++h)adj[h]=gate[x][h+d.rank[x]]/comb[n-1][h+d.rank[x]];')
r=r.replace('if(p){','{')
r=r.replace('             double sum=0,val[R];','             double sum=0,val[R];')
r=r.replace('sum+=p*z;val[j]=z;', 'val[j]=z*factor(d,x,b,j);sum+=p0[x][id]*val[j];')
r=r.replace('double &p=d.countLaw[x][id];','double &p=p0[x][id];p=d.countLaw[x][id];')
r=r.replace('auto&p=d.countLaw[x][d.id(b,j)];','auto&p=p0[x][d.id(b,j)];')
r=r.replace('p=z>0?p/z:1./(d.l[b]+1);\n               }','''p=z>0?p/z:1./(d.l[b]+1);
                  law[x][d.id(b,j)]=p*factor(d,x,b,j);
               }
               double norm=0;
               for(int j=0;j<=d.l[b];++j)norm+=law[x][d.id(b,j)];
               for(int j=0;j<=d.l[b];++j)law[x][d.id(b,j)]/=norm;''')
r=r.replace('copy_n(prefix[k],len[k],slot[x]+d.rank[x]);','''double norm=0;
            for(int t=0;t<len[k];++t){
               double q=prefix[k][t]/comb[n-1][t+d.rank[x]];
               slot[x][t+d.rank[x]]=q;norm+=q;
            }
            for(int t=0;t<n;++t)slot[x][t]/=norm;''')
r=r.replace('logf(','log(').replace('expf(','exp(')
s=s[:a]+r+s[b:]
Path('tilted.cpp').write_text(s)
