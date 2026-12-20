// Paths through canonical prefixes and a carried interval. A transfer
// exposes a second hole, moves a contiguous donor, then settles the old one.
namespace carry{
using namespace routing;
using I=I64;
struct Cell{double score;int prev,how;};
struct Record{int scan,first,last,length,tail;};
double val(const Sol&s){return s.bill>capB?-1:100.*(Q+s.arcs.gain)/max(1,Q+100000*(n-1))*exp(-s.arcs.risk*2.e-6-s.bill*invB);}
struct Model{
  bool rev;int w,num;
  int p[Max],l[Max],h[Max],id[Max],lastPred[Max];
  Load pref[Max];
  int back[Max][Max],front[Max][Max],count[Max][Max];
  double price[Max][Max],reserve;
  vector<Cell>tab;
  long long live=0,tested=0,taken=0;
  int jumps=0,terminal=0;
  double score=0;
  // For each (r,m), all feasible scan ends are one interval.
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
  bool clear(int x,int y,int a,int b)const{
      return !edges||count[y][b]-count[x][b]==count[y][a]-count[x][a];
  }
  Load load(int a,int b)const{return pref[b]-pref[a];}
  bool backward=false;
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
  void prepare(const Seq&q,bool orientation,int width,double mu){
     rev=orientation;w=width;num=1+2*w;auto s=eval(q);double H=max(1,Q+s.arcs.gain);
     reserve=mu*invB*H;
     for(int i=0;i<n;i++){
        int v=p[i]=q[rev?n-1-i:i];id[v]=i;
        l[i]=rev?n-1-Hi[v]:Lo[v];h[i]=rev?n-1-Lo[v]:Hi[v];
        auto a=job[v];if(rev)swap(a.tok,a.fee);pref[i+1]=pref[i]+a;
     }
     for(int i=0;i<n;i++){
       if(edges){
          fill_n(count[i+1],n+1,0);
          for(int v:(rev?pre[p[i]]:post[p[i]]))count[i+1][id[v]+1]=1;
          for(int j=1,c=0;j<=n;j++)count[i+1][j]=count[i][j]+(c+=count[i+1][j]);
       }
       int a=-n,b=n;
       for(int j=i;j<n;j++){
          a=max(a,l[j]-j);b=min(b,h[j]-j);back[i][j+1]=a;front[i][j+1]=b;
       }
     }
     for(int i=-1;i<n;i++)for(int j=0;j<n;j++){
        auto e=[&](int k){
           int a=k<0?n:p[k],b=p[j];Link x=rev?arc[b][a]:arc[a][b];return x.gain-H*2e-6*x.risk;
        };
        price[i+1][j]=e(i)-e(j-1);
     }
     labels.clear();labels.resize((n+1)*(n+1));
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
     tab.assign(labels.size(),Cell{-1e100,-1,0});
     tab[0].score=0;
  }
  // Apply a normalized transition. id -1 stands for the source dummy.
  void extend(int x,int donors){
     ++live;auto [t,a,r,m,last]=read(x);
     double f=tab[x].score;
     if(!m){
        if(t<n)put(idx(t+1,t+1,0),x,1,f+price[last+1][t]);
     }else{
        double q=f+price[last+1][a];
        put(idx(t-m+1,r,m-1,m>1),x,2,q);
        if(t<n&&l[t]<=t-m&&front[a][r]>=t+1-r&&clear(a,r,t,t+1))
           put(idx(t-m+1,r,m),x,1,f+price[last+1][t]-reserve*flip(load(a,r),load(t,t+1)));
     }
     int stop=min(w,n-1-t);
     for(int d=1;d<=stop;d++){
        int j=t+d;
        if(l[j]>t-m||front[t][j]<1||!clear(t,j,j,j+1))continue;
        double z=f+price[last+1][j];
        if(!m){
           put(idx(t+1,j,d),x,d<<4,z-reserve*flip(load(t,j),load(j,j+1)));
           continue;
        }
        for(int b=1;b<=donors&&j+b<=n;b++){
           int end=j+b; ++tested;
           if(back[j][end]>-m-d||front[t][j]<b||front[a][r]<t-r+b
               ||!clear(a,r,j,end)||!clear(t,j,j,end))break;
           double v=z+price[end][a]-reserve*flip(load(a,r)+load(t,j),load(j,end));
           int code=(b<<12)|(d<<4);
           put(idx(t+b+1,j,d-1,d>1),x,code+3,v+price[r][t]);
           if(end<n&&l[end]<=t+b&&front[t][j]>=b+1&&clear(t,j,end,end+1)){
              put(idx(t+b+1,j,d),x,code+4,v+price[r][end]-reserve*flip(load(t,j),load(end,end+1)));
           }
        }
     }
  }
  Seq solve(int donors,double deadline){
     for(int k=0;k<n;k++){
        if(!(k%8)&&sec()>deadline)return {};
        for(int x:layers[k])if(tab[x].score>-1.e90)extend(x,donors);
     }
     terminal=idx(n,n,0);
     for(int i=0;i<n;i++){int x=idx(n,i,0);if(tab[x].score>tab[terminal].score)terminal=x;}
     score=tab[terminal].score;
     return trace(terminal);
  }
  Seq trace(int terminal){
     Seq path;
     for(int x=terminal;x;x=tab[x].prev)path.push_back(x);
     reverse(path.begin(),path.end());Seq y;jumps=0;
     for(int x:path){
        int how=tab[x].how;auto [t,a,r,m,last]=read(tab[x].prev);
        int b=how>>12,d=(how>>4)&255,j=t+d;
        switch(how&15){
          case 0:y.push_back(p[j]);break;
          case 1:y.push_back(p[t]);break;
          case 2:y.push_back(p[a]);break;
          case 3:case 4:y.insert(y.end(),p+j,p+j+b);y.insert(y.end(),p+a,p+r); y.push_back(p[(how&15)==3?t:j+b]);++jumps;break;
        }
     }
     if(rev)reverse(y.begin(),y.end());return y;
  }
};
}
