// Reduced losses on cut indices. The identity permutation reconnects the
// current route. Each cut index is both a tail and a head resource.
struct Global {
 struct Arc {D w;int i,j;};
 D x[Max],p[Max],c[Max],at[Max],def[Max],slack[Max];
 D ap[Max][Max];
 // Smooth interpolation only for choosing cut sets. No proof depends on it.
 static constexpr int G=12288;
 D mass,Gx[G+1]{},Gy[G+1]{},u[Max],v[Max+1];
 int succ[Max],pred[Max];
 vector<int> neigh[Max];
 D dF(D t)const{
    D a=t*G/mass;
    int i=max(0,min(G-1,int(a)));D f=a-i;
    return Gy[i]*(1.-f)+Gy[i+1]*f;
 }
 D F(D t)const{
    D a=t*G/mass;
    int i=max(0,min(G-1,int(a)));D f=a-i;
    return Gx[i]+(Gy[i]+(Gy[i+1]-Gy[i])*.5*f)*f*mass/G;
 }
 D pairLoss(int a,int b)const{
    D s=x[a]+x[b],t=p[a]+p[b];
    D l=0,r=mass-s;
    if(a==n)r=l;
    else if(b==n)l=r;
    else for(int z=0;z<16;++z){
        D mid=.5*(l+r);
        if(dF(mid+s)-dF(mid)>t)l=mid;else r=mid;
    }
    D m=(l+r)*.5;
    return (m*t+p[b]*x[a]+F(m)-F(m+s)-c[a]-c[b])*(500*invB);
 }
 void build(const Seq& s,Sol score){
    D H=max(1,Q+score.arcs.gain);
    mass=0;
    for(int i:s){x[i]=job[i].tok+4*job[i].fee;p[i]=job[i].fee;at[i]=mass;mass+=x[i];}
    Seq order=s;sort(order.begin(),order.end(),[&](int i,int j){return p[i]*x[j]>p[j]*x[i];});
    D sy=0,sx=0;int k=0;
    for(int i:order){
       c[i]=sx;
       while(k<=G&&k*mass/G<=sx+x[i]){
          Gy[k]=sy+(k*mass/G-sx)*p[i]/x[i];
          if(k)Gx[k]=Gx[k-1]+(Gy[k-1]+Gy[k])*.5*mass/G;
          ++k;
       }
       sx+=x[i];sy+=p[i];
    }
    for(int i:order)c[i]=p[i]*c[i]+F(c[i])-F(c[i]+x[i]);
    p[n]=x[n]=c[n]=0;
    auto penalty=[&](int i){
       if(i==n)return 0.;
       return (p[i]*at[i]+F(at[i])-F(at[i]+x[i])-c[i])*(500*invB);
    };
    for(int i=0;i<=n;++i){
       int a=i?s[i-1]:n;
       for(int j=0;j<=n;++j){
          int b=j<n?s[j]:n;
          if(a==b){ap[i][j]=1.e10;continue;}
          D ab=pairLoss(a,b);
          ap[i][j]=ab-1000.*(arc[a][b].gain/H-arc[a][b].risk/500000.);
          if(i==j)slack[i]=penalty(a)+penalty(b)-ab;
       }
       u[i]=v[i]=0;
    }
    int N=n+1;v[N]=0;
    D d[Max+1];int prev[Max+1],match[Max+1];bool seen[Max+1];
    fill_n(match,N+1,-1);
    for(int i=0;i<N;++i){
       fill_n(d,N,1e30);fill_n(seen,N+1,false);
       int q=N;match[q]=i;
       do{
          int a=match[q],pick=-1;seen[q]=true;D b=1e30;
          for(int j=0;j<N;++j)if(!seen[j]){
             D r=ap[a][j]-u[a]-v[j];
             if(r<d[j])d[j]=r,prev[j]=q;
             if(d[j]<b)b=d[j],pick=j;
          }
          for(int j=0;j<=N;++j)if(seen[j])u[match[j]]+=b,v[j]-=b;else d[j]-=b;
          q=pick;
       }while(match[q]>=0);
       while(q!=N){match[q]=match[prev[q]];q=prev[q];}
    }
    for(int i=0;i<=n;++i){
       succ[match[i]]=i;pred[i]=match[i];
       for(int j=0;j<=n;++j)ap[i][j]-=u[i]+v[j];
       def[i]=max(0.,ap[i][i]+slack[i]);
    }
    for(int i=0;i<=n;++i){
       auto&b=neigh[i];b.clear();
       for(int j=1;j<n;++j)if(j!=i)b.push_back(j);
       auto key=[&](int j){return min(ap[i][j],ap[j][i])-def[j]*.25;};
       partial_sort(b.begin(),b.begin()+min(12,(int)b.size()),b.end(),[&](int a,int q){return key(a)<key(q);});
       if(b.size()>12)b.resize(12);
    }
 }
 Seq choose(int m,mt19937_64&rng,int mode){
    if(m==n){Seq c(n+1);iota(c.begin(),c.end(),0);return c;}
    int seed=1;D a=-1;
    for(int i=1;i<n;++i){
       D w=def[i]+.005;
       D z=pow((rng()%1000000+1)/1000001.,1./w);
       if(z>a)a=z,seed=i;
    }
    Seq c;
    bitset<Max> seen;seen.set(0);seen.set(n);
    auto add=[&](int i){
       if(i>0&&i<n&&!seen[i]&&int(c.size())<m-1)c.push_back(i),seen.set(i);
    };
    add(seed);
    if(mode==3){
       vector<pair<D,int>> v;
       for(int i=1;i<n;++i)v.emplace_back(-def[i]+(rng()%1000)*.0002,i);
       sort(v.begin(),v.end());
       for(auto [z,i]:v)add(i);
    }else{
       while(int(c.size())<m-1){
          int x=c[rng()%c.size()];
          if((rng()&7)==0)add(1+rng()%(n-1));
          if(mode==5){
            add(x-1);add(x+1);
          }else{
            add(succ[x]);add(pred[x]);
          }
          int a=rng()%(neigh[x].size()+1);
          if(a) add(neigh[x][rng()%a]);
       }
    }
    c.push_back(0);c.push_back(n);sort(c.begin(),c.end());return c;
 }
};
