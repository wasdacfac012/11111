from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'compact.hpp').read_text()
a=s.index('  inline void put');b=s.index('  void prepare',a)
s=s[:a]+'''  bool backward=false;
  vector<double> V;
  double force[Max][Max];
  void hit(int l,int r,double z){
     int i=l<0?n:p[l],j=r==n?n:p[r];if(rev)swap(i,j);
     force[i][j]=max(force[i][j],z);
  }
  inline void put(int y,int parent,int how,double q){
     if(!backward){
        if(q>tab[y].score)tab[y]={q,parent,how},++taken;
        return;
     }
     double h=q+V[y];V[parent]=max(V[parent],h-tab[parent].score);
     if(h< -1.e80)return;
     auto [t,a,r,m,z]=read(parent);
     int d=(how>>4)&255,b=how>>12;
     switch(how&15){
        case 1:hit(z,t,h);break;
        case 2:hit(z,a,h);break;
        case 0:hit(z,t+d,h);break;
        case 3:case 4:hit(z,t+d,h);hit(t+d+b-1,a,h);hit(r-1,(how&15)==3?t:t+d+b,h);break;
     }
  }
  bool profile(int donors,double stop){
     for(auto&row:force)fill_n(row,n+1,-1.e100);
     V.assign(tab.size(),-1.e100);
     for(int r=0;r<=n;r++){
       int y=idx(n,r,0);if(tab[y].score<=-1.e90)continue;
       V[y]=0;hit(r-1,n,tab[y].score);
     }
     backward=true;
     for(int k=n-1;k>=0;k--){
        if(!(k%8)&&sec()>stop){backward=false;return false;}
        for(int x:layers[k])if(tab[x].score>-1.e90)extend(x,donors);
     }
     backward=false;assert(fabs(V[0]-score)<1.e-5);
     return true;
  }
'''+s[b:]
(here/'profile.hpp').write_text(s)
