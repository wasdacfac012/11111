// Exact recovery of an integer residual assignment.
// First k rows are supplies, first k columns are demands.
// Remaining rows and columns are paired with identical indices at zero cost.
namespace capacity {
using Mat=vector<vector<L>>;
using IV=vector<int>;
struct Assignment{
 int n;IV row,col;VL u,v;
 explicit Assignment(int z):n(z),row(n+1,-1),col(n,-1),u(n),v(n){}
 L value(const Mat&w)const{
    L z=0;for(int i=0;i<n;++i)z+=w[i][col[i]];return z;
 }
 void match(int i,int j){
   assert(row[j]<0&&col[i]<0);row[j]=i;col[i]=j;
 }
 void solve(const Mat&w){
   VL work(n);IV prev(n),tag(n+1,-1);
   for(int i=0;i<n;i++)if(col[i]<0){
     row[n]=i;int t=n;
     fill(work.begin(),work.end(),INF);
     do{
       tag[t]=i;int x=row[t],y=-1;L best=INF;
       for(int j=0;j<n;j++)if(tag[j]!=i){
          L c=w[x][j]-u[x]-v[j];assert(c>=0);
          if(c<work[j])work[j]=c,prev[j]=t;
          if(work[j]<best)best=work[j],y=j;
       }
       assert(y>=0);u[i]+=best;
       for(int j=0;j<n;j++)if(tag[j]==i)u[row[j]]+=best,v[j]-=best;else work[j]-=best;
       t=y;
     }while(row[t]>=0);
     do{row[t]=row[prev[t]];col[row[t]]=t;t=prev[t];}while(t!=n);
   }
   assert(value(w)==accumulate(u.begin(),u.end(),0LL)+accumulate(v.begin(),v.end(),0LL));
 }
};
struct Stats{L lower,answer;int kept;};
Stats restore(const Mat&w,int k,Assignment*out=nullptr){
  int n=w.size();for(int a=k;a<n;++a)assert(w[a][a]==0);
  if(!k){
     if(out){*out=Assignment(n);for(int j=0;j<n;j++)out->match(j,j);}
     return {0,0,0};
  }
  Mat dist(k,VL(n)),small(k,VL(k));vector<IV> back(k,IV(n));
  for(int i=0;i<k;i++){
     dist[i]=w[i];fill(back[i].begin(),back[i].end(),i);
     IV available(n-k);iota(available.begin(),available.end(),k);
     while(available.size()){
        auto it=min_element(available.begin(),available.end(),[&](int a,int b){return dist[i][a]<dist[i][b];});
        int mid=*it;*it=available.back();available.pop_back();
        L base=dist[i][mid];
        for(int j=0;j<n;j++)if(base+w[mid][j]<dist[i][j])dist[i][j]=base+w[mid][j],back[i][j]=mid;
     }
     copy_n(dist[i].begin(),k,small[i].begin());
  }
  Assignment transport(k);transport.solve(small);L lb=transport.value(small);Assignment full(n);
  for(int j=0;j<n;j++){
     L pi=-INF;
     for(int i=0;i<k;i++)pi=max(pi,transport.u[i]-dist[i][j]);
     full.u[j]=j<k?transport.u[j]:pi;full.v[j]=-pi;
     if(j<k)assert(full.v[j]==transport.v[j]);
  }
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)assert(full.u[i]+full.v[j]<=w[i][j]);
  vector<IV> paths;
  for(int i=0;i<k;++i){
     int j=transport.col[i];IV rev{j};
     do{int h=back[i][j];assert(w[h][j]==full.u[h]+full.v[j]);rev.push_back(h);j=h;}while(j>=k);
     assert(j==i);paths.push_back(move(rev));
  }
  stable_sort(paths.begin(),paths.end(),[](const IV&a,const IV&b){return a.size()<b.size();});
  int kept=0;
  for(auto&rev:paths){
     bool ok=true;for(int x:rev)if(x>=k&&full.col[x]>=0)ok=false;
     if(!ok)continue;
     ++kept;for(int i=1;i<int(rev.size());i++)full.match(rev[i],rev[i-1]);
  }
  for(int i=k;i<n;++i)if(full.col[i]<0)full.match(i,i);
  full.solve(w);L optimum=full.value(w);if(out)*out=move(full);return{lb,optimum,kept};
}
}
