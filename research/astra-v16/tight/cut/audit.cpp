// Compare the transportation value to re-solving each residual assignment.
// Input anchors are used to select sample prefixes, never by the constructor.
#include "model.hpp"
#include "positions.hpp"
Model m;
using V=vector<int>;
double ap(int k,const function<double(int,int)> &cost){
  vector<double>u(k+1),v(k+1),d(k+1);
  V p(k+1),back(k+1),mark(k+1);
  for(int row=1;row<=k;row++){
     p[0]=row;fill(d.begin(),d.end(),1.e30);
     int j=0;
     do{
        int i=p[j];mark[j]=row;
        double best=1.e30;int w=-1;
        for(int z=1;z<=k;z++)if(mark[z]!=row){
           double r=cost(i-1,z-1)-u[i]-v[z];
           if(r<d[z])d[z]=r,back[z]=j;
           if(d[z]<best)best=d[z],w=z;
        }
        assert(w>=0&&best<1.e23);
        for(int z=0;z<=k;z++)
           if(mark[z]==row)u[p[z]]+=best,v[z]-=best;else d[z]-=best;
        j=w;
     }while(p[j]);
     do{p[j]=p[back[j]];j=back[j];}while(j);
  }
  return -v[0];
}
void examine(int cut,const Seq &p,bool positions,const Shipment &f){
 const Travel&t=positions?timetable:road;
 V rows,cols;
 if(!positions)rows.push_back(p[cut-1]),cols.push_back(n);
 for(int j=cut;j<n;++j)rows.push_back(p[j]),cols.push_back(positions?j:p[j]);
 auto cost=[&](int i,int j){
    int u=rows[i],v=cols[j];
    return positions?slots.ell[u][v]:slots.contact[u][v]-slots.a[u]-slots.b[v];
 };
 double assignment=ap(int(rows.size()),cost);
 // Re-optimize transportation with transshipment through surviving matched pairs only.
 // We do not merge zero-distance classes because some members are now absent.
 V alive(n+1),present(n+1),inv(n+1);
 for(int j=0;j<=n;j++)inv[t.root[j]]=j;
 for(int i:rows)alive[i]=1;
 for(int j:cols)present[t.root[j]]=1;
 V s,d,r;
 for(int j=0;j<=n;j++){
    if(alive[j]&&present[j])r.push_back(j);
    else if(alive[j])s.push_back(j);
    else if(present[j])d.push_back(j);
 }
 assert(s.size()==d.size());
 auto direct=[&](int i,int dest){
    int j=inv[dest];return positions?slots.ell[i][j]:slots.contact[i][j]-slots.a[i]-slots.b[j];
 };
 vector<vector<double>> dist;
 for(int i:s){
    vector<double> z(n+1,1e25);
    for(int j:r)z[j]=direct(i,j);
    for(int j:d)z[j]=direct(i,j);
    V rem=r;
    while(!rem.empty()){
       auto it=min_element(rem.begin(),rem.end(),[&](int x,int y){return z[x]<z[y];});
       int u=*it;if(z[u]>=1.e23)break;
       *it=rem.back();rem.pop_back();
       for(int j:rem)z[j]=min(z[j],z[u]+max(0.,direct(u,j)));
       for(int j:d)z[j]=min(z[j],z[u]+max(0.,direct(u,j)));
    }
    dist.push_back(move(z));
 }
 double restricted=ap(int(s.size()),[&](int i,int j){return dist[i][d[j]];});
 assert(f.total<=restricted+1.e-2&&restricted<=assignment+1.e-2);
 cout<<n<<","<<cut<<","<<(positions?"position":"contact")<<","<<s.size()<<","<<f.k<<","<<f.total<<","<<setprecision(14)<<max(0.,restricted)<<","<<max(0.,assignment)<<"\n";
}
int main(int argc,char**argv){
  AstraTextReader rd;
  if(argc<2||!rd.load()||!rd.finish())return 2;
  Seq p(n);ifstream file(argv[1]);
  for(int&i:p){file>>i;--i;}
  auto sol=eval(p);assert(sol.bill<=capB);
  m.init(true);double ratio=double(m.minBill)/(capB*ScaleF);
  m.learn(max(1,Q+sol.arcs.gain),ratio>.988?14.:1.,0);slots.init(m,10);
  Shipment a[2],b[2];
  for(int t=0;t<n;t++){
     int y=p[t],x=t?p[t-1]:n,pos=t&1;
     auto &f=a[pos],&g=b[pos],&ff=a[1-pos],&gg=b[1-pos];
     f.prepare(road,x);g.prepare(timetable,timetable.root[t]);
     ff.extend(f,road,road.root[y],x);gg.extend(g,timetable,y,timetable.root[t]);
     if((t+1)==n/4||(t+1)==n/2||(t+1)==3*n/4){
        examine(t+1,p,false,ff);examine(t+1,p,true,gg);
     }
  }
}
