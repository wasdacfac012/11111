// A general pairwise order penalty is an additional linear observable on skew(G).
// R[i,j] means a penalty when task in anchor slot i precedes task in anchor slot j.
struct PairDP:DP{
 alignas(64) double R[N][N],J[N][N],pref[N][N];
 double basePair=0;
 void setupPair(){
    basePair=0;
    for(int i=0;i<=n;i++)pref[0][i]=pref[i][0]=0;
    for(int i=0;i<n;i++){
       double z=0;
       for(int j=0;j<n;j++){
          if(i<j)basePair+=R[i][j];
          z+=R[i][j];
          pref[i+1][j+1]=pref[i][j+1]+z;
       }
    }
    auto rect=[&](int i,int j){
       int x=l[i]/2,y=r[i]/2,a=l[j]/2,b=r[j]/2;
       return (pref[y][b]-pref[y][a])-(pref[x][b]-pref[x][a]);
    };
    for(int i=0;i<k;++i){
       J[i][i]=0;
       for(int j=0;j<i;++j)J[i][j]=.5*(rect(i,j)-rect(j,i)),J[j][i]=-J[i][j];
    }
 }
 double expectedPair()const{
    double z=basePair;
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)z+=J[i][j]*G[i][j];
    return z;
 }
 double pairCoef(int t)const{
    double z=0;
    for(int i=0;i<k;i++)if(G[i][t]!=0){
       double s=0;
       for(int j=0;j<k;++j)s+=J[i][j]*G[t][j];
       z+=G[i][t]*s;
    }
    return z;
 }
 void pressure(int mode){
    int rank[N];for(int i=0;i<n;i++)rank[q[i]]=i;
    for(int i=0;i<n;i++){
       auto u=p[i];
       for(int j=0;j<n;j++){
          auto v=p[j];
          R[i][j]=0;
          if(i<=j)continue;
          bool same=rank[u]>rank[v];
          if(preds[u].test(v)||Hi[v]<Lo[u]){
             R[i][j]=200000.;
          }else if(mode>0&&same){
             // Penalize common order violations that could cause window failures.
             int up=i>Hi[v],down=j<Lo[u];
             R[i][j]+=up||down?40000.:0.;
             if(mode>=2)R[i][j]+=20000./max(1,n)*(i-j);
          }
       }
    }
    setupPair();
 }
 double decide(mt19937_64&rng){
    Seq order(k);iota(order.begin(),order.end(),0);shuffle(order.begin(),order.end(),rng);
    double cost=expectedCost();
    for(int t:order){
       double p=prob(t),b=costCoef(t);int x=p>.5;
       if(p>1.e-8&&p<1.-1.e-8){
          double d=pairCoef(t)+mu*H/capB*b;
          auto score=[&](int v){
             double h=stepFactor(t,v);
             return expectedEdges(t,h,v)-d*h;
          };
          x=score(1)>score(0);
       }
       double h=stepFactor(t,x);cost+=h*b;
       commit(t,x,h);
    }
    return cost;
 }
};
