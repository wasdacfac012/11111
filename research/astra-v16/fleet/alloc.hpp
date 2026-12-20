#pragma once
// Row assignment with convex integer congestion, no column duplication.
template<class Unit>
static double allocate_rows(const vector<vector<double>>&a,Unit f,vector<int>&at){
 int N=a.size(),M=a[0].size();const double Big=1e60;
 vector<double> u(N),v(M),dr(N),dc(M);
 vector<int> load(M),seen(N),from(M);
 at.assign(N,-1);
 for(int j=0;j<M;j++)v[j]=f(j,0);
 for(int i=0;i<N;i++){
    u[i]=Big;
    for(int j=0;j<M;j++)u[i]=min(u[i],a[i][j]+v[j]);
    if(u[i]>.9*Big)return Big;
    fill(dr.begin(),dr.end(),Big);dr[i]=0;
    fill(dc.begin(),dc.end(),Big);
    fill(seen.begin(),seen.end(),0);
    int end=-1;double D=Big;
    while(true){
       int h=-1;double low=D;
       for(int r=0;r<=i;r++)if(!seen[r]&&dr[r]<low)h=r,low=dr[r];
       if(h<0)break;
       seen[h]=1;
       for(int j=0;j<M;j++){
         double x=low+max(0.,a[h][j]+v[j]-u[h]);
         if(x<dc[j]){
            dc[j]=x;from[j]=h;
            double y=x+max(0.,f(j,load[j])-v[j]);
            if(y<D){D=y;end=j;}
         }
       }
       for(int r=0;r<i;r++)dr[r]=min(dr[r],dc[at[r]]);
    }
    if(end<0||D>.9*Big)return Big;
    for(int r=0;r<=i;r++)u[r]+=max(0.,D-dr[r]);
    for(int j=0;j<M;j++)v[j]+=max(0.,D-dc[j]);
    ++load[end];
    while(end>=0){int r=from[end];swap(end,at[r]);}
 }
 double total=0;
 for(int i=0;i<N;i++)total+=a[i][at[i]];
 for(int j=0;j<M;j++){
    for(int t=0;t<load[j];t++)total+=f(j,t);
#ifdef CHECK_PRICE
    for(int i=0;i<N;i++){
      if(at[i]==j)assert(abs(u[i]-v[j]-a[i][j])<1e-5);
      assert(a[i][j]+v[j]+1e-5>=u[i]);
    }
    if(load[j])assert(v[j]+1e-5>=f(j,load[j]-1));
    assert(v[j]<=f(j,load[j])+1e-5);
#endif
 }
 return total;
}
