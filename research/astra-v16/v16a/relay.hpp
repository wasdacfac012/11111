// Discrete path with one open bond. For each adjacent block transposition
// that crosses the gap, any of the three new boundaries can be the next gap.
namespace relay16 {
using namespace routing;
constexpr int M=Max+1;
struct Path {
 int a[M],e;bitset<M> lock;
 Sol full;
};
struct Move{
 double key;int parent,l,m,r,pos,edge;
 Sol v;
 bool operator<(const Move& b)const{return key>b.key;}
};
struct Relay{
 double w[M][M],u[M],v[M],base,H,price;
 Seq best;
 Sol ans;
 mt19937 rng;
 Load pref[M];
 int idx[M],fw[M],bw[M];
 int stamp=0,seen[M][M]{};
 long long moves=0,proposals=0,changes=0;
 int depth=0;
 double val(Sol s){return log(max(1,Q+s.arcs.gain))-s.arcs.risk/500000.-s.bill*invB;}
 double evalArc(int a,int b){return arc[a][b].gain-H*arc[a][b].risk/500000.;}
 void init(){
   H=max(1,Q+ans.arcs.gain);price=H*invB;
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
     bool ok=i==n?j!=n&&Lo[j]==0:j==n?Hi[i]==n-1:
       i!=j&&Lo[i]+1<=Hi[j]&&Hi[i]+1>=Lo[j]&&!preds[i][j]&&(preds[j]&succs[i]).none();
     w[i][j]=ok?evalArc(i,j):-1.e10;
   }
   for(int rep=0;rep<16;rep++){
     double y[M];fill_n(y,n+1,-1e12);
     for(int i=0;i<=n;i++){
       double z=-1e12;
       for(int j=0;j<=n;j++)z=max(z,w[i][j]-v[j]);
       u[i]=.5*(u[i]+z);
       for(int j=0;j<=n;j++)y[j]=max(y[j],w[i][j]-u[i]);
     }
     for(int j=0;j<=n;j++)v[j]=.5*(v[j]+y[j]);
   }
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]-=u[i]+v[j];
 }
 void apply(const Path &x,const Move&t,Path& y){
   y=x;
   int l=t.l,m=t.m,r=t.r;
   copy(x.a+m+1,x.a+r+1,y.a+l+1);
   copy(x.a+l+1,x.a+m+1,y.a+l+r-m+1);
   y.full=t.v;y.e=t.pos;
   for(int h:{l,l+r-m,r})if(h!=y.e)y.lock[y.a[h]]=1;
 }
 template<bool audit> void expand(const Path& x,int id,int d,double noise,vector<Move>& out){
    int e=x.e;auto a=x.a;
    for(int i=1;i<=n;i++){
       int j=a[i];idx[j]=i;fw[i]=Hi[j]+1-i;bw[i]=i-Lo[j]-1;
       pref[i]=pref[i-1]+job[j];
    }
    int crossRight[M],crossLeft[M];fill_n(crossRight,n+1,n+1);fill_n(crossLeft,n+1,0);
    for(int j=0;j<n;j++)for(int h:post[j]){
       if(idx[j]>e)crossRight[idx[h]]=min(crossRight[idx[h]],idx[j]);
       if(idx[h]<=e)crossLeft[idx[j]]=max(crossLeft[idx[j]],idx[h]);

    }
    auto emit=[&](int l,int m,int r){
       if(x.lock[a[l]]||x.lock[a[m]]||x.lock[a[r]])return;
       int A=a[l],B=a[l+1],C=a[m],D=a[m+1],E=a[r],F=a[r+1];
       auto v=x.full;
       v.arcs=v.arcs-arc[A][B]-arc[C][D]-arc[E][F]+arc[A][D]+arc[E][B]+arc[C][F];
       if(!flat)v.bill+=flip(pref[m]-pref[l],pref[r]-pref[m]);
       ++moves;
       double diff=v.arcs.gain-ans.arcs.gain-H*(v.arcs.risk-ans.arcs.risk)/500000.-price*(v.bill-ans.bill);
       if(audit||(diff>0&&v.bill<=capB&&val(v)>base+1e-14)){
          Path y;apply(x,{0,id,l,m,r,l,0,v},y);
          Seq p(y.a+1,y.a+1+n);Sol z=eval(p);
          if(z.bill!=v.bill||z.arcs.gain!=v.arcs.gain||z.arcs.risk!=v.arcs.risk)throw logic_error("illegal shift");
          if(v.bill<=capB&&val(v)>base+1e-14){base=val(v);ans=v;best=move(p);depth=d;changes++;}
       }
       double q=diff-price*max(0LL,v.bill-capB)*15;
       double b[3]={w[A][D],w[E][B],w[C][F]};
       int gap[3]={l,l+r-m,r};
       // Defer the worst new boundary. The other two stay fixed down this branch.
       int h=min_element(b,b+3)-b;
       if(q-b[h] < -45000)return;
       int edge=h==0?A*M+D:h==1?E*M+B:C*M+F;
       double z=q-b[h]+noise*(rng()*0x1p-32-.5);
       out.push_back({z,id,l,m,r,gap[h],edge,v});++proposals;
    };
    int limit=n;
    for(int m=e+1;m<n;m++){
       limit=min(limit,fw[m]);
       if(!limit)break;
       for(int r=m+1;r<=n&&r<=m+limit;r++){
           if(bw[r]<m-e||crossRight[r]<=m)break;
           emit(e,m,r);
       }
    }
    limit=n;
    for(int m=e-1;m>0;m--){
       limit=min(limit,bw[m+1]);if(!limit)break;
       for(int l=m-1;l>=0&&l>=m-limit;l--){
          if(fw[l+1]<e-m||crossLeft[l+1]>m)break;
          emit(l,m,e);
       }
    }
 }
 Seq run(Seq p,double deadline,unsigned seed,int width=256,int D=24){
    ans=eval(p);best=p;base=val(ans);rng.seed(seed);
    if(n<3||ans.bill>capB||Q+ans.arcs.gain<=0)return p;
    init();
    for(int round=0;round<10&&sec()<deadline-.003;round++){
      Path start{};start.a[0]=start.a[n+1]=n;start.full=ans;copy(best.begin(),best.end(),start.a+1);
      vector<Path> wave(n+1,start),next;for(int i=0;i<=n;i++)wave[i].e=i;
      vector<Move> opts;
      for(int d=1;d<=D&&!wave.empty();d++){
         opts.clear();
         for(int i=0;i<int(wave.size());i++){
            if((i%8==0)&&sec()>deadline-.003)return best;
            expand<false>(wave[i],i,d,round?5000+2500*round:0,opts);
            if(opts.size()>100000){nth_element(opts.begin(),opts.begin()+width*6,opts.end());opts.resize(width*6);}
         }
         int k=min(int(opts.size()),width*6);
         if(k<int(opts.size()))nth_element(opts.begin(),opts.begin()+k,opts.end());
         sort(opts.begin(),opts.begin()+k);
         next.clear();stamp++;
         for(int i=0;i<k&&int(next.size())<width;i++){
            auto&t=opts[i];int &s=seen[t.edge/M][t.edge%M];if(s==stamp)continue;s=stamp;
            next.emplace_back();apply(wave[t.parent],t,next.back());
         }
         wave.swap(next);
      }
    }
    return best;
 }
};
}
