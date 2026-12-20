// Free-window variant, needs the Astra routing namespace. C++17.
namespace gap16 {
using namespace routing;
struct Gap {
 static constexpr int M=Max+1;
 struct Route{
   int p[M]; // 0 dummy, 1..n jobs
   int e; // broken after p[e]
   bitset<M> lock; // keep these newly assigned outgoing arcs
   Sol val; // one arc missing
   double sc;
   int next(int i)const{return p[(i==n)?0:i+1];}
 };
 struct Step{
   int parent,l,r; Sol v; double key; int a,b;
   bool operator<(const Step& z) const{return key>z.key;}
 };
 double w[M][M],u[M],v[M],H;
 int seen[M][M]={},stamp=0;
 Load sum[M]; Seq best; Sol ans;
 double saved=0;
 long long checks=0,states=0,changes=0;
 int depth=0;
 int memo[M][M]={},epoch=0,idx[M],jt[M],tail[M],head[M],left[M][28],right[M][28],lim;
 double future[M][M];
 Load origin[M];
 void init_future(){
   ++epoch;lim=min(28,n+1);origin[0]={};
   for(int i=0;i<=n;i++){
     if(i>0)origin[i]=origin[i-1]+job[best[i-1]];
     tail[i]=i==0?n:best[i-1];head[i]=i==n?n:best[i];
     idx[tail[i]]=i;jt[head[i]]=i;
   }
   for(int i=0;i<=n;i++){
     pair<double,int> L[M],R[M];
     for(int j=0;j<=n;j++){
       int a=tail[j],b=head[j];L[j]={w[a][b]-w[i][b],j};R[j]={w[a][b]-w[a][i],j};
     }
     if(lim<n+1){nth_element(L,L+lim,L+n+1);nth_element(R,R+lim,R+n+1);}
     for(int k=0;k<lim;k++){left[i][k]=L[k].second;right[i][k]=R[k].second;}
   }
 }
 double peek(int a,int b){
   if(memo[a][b]==epoch)return future[a][b];
   memo[a][b]=epoch;
   int i=idx[a],j=jt[b];double z=w[a][b];
   if(i<=j){
     for(int x=0;x<lim;x++){
       int l=left[a][x];double g=w[a][head[l]]-w[tail[l]][head[l]];
       for(int y=0;y<lim;y++){
         int r=right[b][y]; if(r<=l || (l<=j&&r>=i))continue;
         Load block=origin[r]-origin[l];
         I64 diff= r<i?flip(block,origin[i]-origin[r]):flip(origin[l]-origin[j],block);
         double candidate=g+w[tail[r]][b]-w[tail[r]][head[r]]-H*eta*invB*diff;
         z=max(z,candidate);
       }
     }
   }
   return future[a][b]=clamp(z,-30000.,18000.);
 }
 
 double eta;
 std::mt19937_64 rnd;
 double val(Sol z)const{
   return log(max(1e-200, double(Q+z.arcs.gain))) - z.arcs.risk/500000. - z.bill*invB;
 }
 void balance(){
   H=max(1,Q+ans.arcs.gain);
   for(int i=0;i<=n;i++){
     u[i]=v[i]=0;
     for(int j=0;j<=n;j++)w[i][j]=i==j?-1e15:arc[i][j].gain-H*arc[i][j].risk/500000.;
   }
   double y[M];
   for(int k=0;k<20;k++){
     fill_n(y,n+1,-1e15);
     for(int i=0;i<=n;i++){
       double m=-1e15;
       for(int j=0;j<=n;j++)m=max(m,w[i][j]-v[j]);
       u[i]=.5*(u[i]+m);
       for(int j=0;j<=n;j++)y[j]=max(y[j],w[i][j]-u[i]);
     }
     for(int j=0;j<=n;j++)v[j]=.5*(v[j]+y[j]);
   }
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]-=u[i]+v[j];
 }
 void apply(const Route& x,const Step& t,Route& y)const{
   int e=x.e,l=t.l,r=t.r; // removes jobs after cuts l to r
   memcpy(y.p,x.p,(n+1)*sizeof(int));
   if(l>e){
     y.e=r; memcpy(y.p+e+1,x.p+l+1,(r-l)*sizeof(int));
     memcpy(y.p+e+r-l+1,x.p+e+1,(l-e)*sizeof(int));
   }else{
     y.e=l; memcpy(y.p+l+1,x.p+r+1,(e-r)*sizeof(int));
     memcpy(y.p+l+1+(e-r),x.p+l+1,(r-l)*sizeof(int));
   }
   y.val=t.v; y.lock=x.lock; y.lock[x.p[e]]=1;y.lock[x.p[r]]=1;
   y.sc=t.key;
 }
 void expand(const Route& x,int id,int k,vector<Step>& all,int d,double noise){
   ++states;
   int e=x.e,a=x.p[e],b=x.next(e);
   pair<double,int> A[M],B[M]; int m=0;
   sum[0]={};
   for(int c=0;c<=n;c++){
     int h=x.p[c],j=x.next(c);
     if(c) sum[c]=sum[c-1]+job[h];
     if(c==e||x.lock[h])continue;
     double cut=w[h][j];
     A[m]={cut-w[a][j],c};B[m]={cut-w[h][b],c};m++;
   }
   if(m>k){
     nth_element(A,A+k,A+m);nth_element(B,B+k,B+m);
     m=k;
   }
   for(int i=0;i<m;i++){
     int l=A[i].second; int h=x.p[l],j=x.next(l);
     auto dl=arc[a][j]-arc[h][j];
     int rlo=l+1,rhi=l<e?e:n+1;
     for(int o=0;o<m;o++){
       int r=B[o].second;
       if(r<rlo||r>=rhi)continue;
       ++checks;
       int t=x.p[r],z=x.next(r);
       Load block=sum[r]-sum[l];
       I64 diff= l<e?flip(block,sum[e]-sum[r]):flip(sum[l]-sum[e],block);
       auto D=dl+arc[t][b]-arc[t][z];
       Sol y{x.val.bill+diff,x.val.arcs+D};
       auto cl=y.arcs+arc[h][z];
       Sol fin{y.bill,cl};
       double close=cl.gain-ans.arcs.gain-H*((cl.risk-ans.arcs.risk)/500000.+(fin.bill-ans.bill)*invB);
       if(close>0&&fin.bill<=capB&&val(fin)>saved+1e-14){
         Route test;apply(x,{id,l,r,y,0,h,z},test);
         best.assign(test.p+1,test.p+1+n);ans=fin;saved=val(ans);depth=d;changes++;
         Sol check=eval(best);assert(check.bill==ans.bill&&check.arcs.gain==ans.arcs.gain&&check.arcs.risk==ans.arcs.risk);
       }
       double challenge=y.arcs.gain-ans.arcs.gain-H*((y.arcs.risk-ans.arcs.risk)/500000.+eta*(y.bill-ans.bill)*invB)+u[h]+v[z];
       if(challenge>=-35000.){challenge+=.6*peek(h,z);all.push_back({id,l,r,y,challenge+noise*(double(rnd()>>11)*0x1p-53-.5),h,z});}
     }
   }
 }
 void run(int width,int k,int D,double noise,double deadline){
   balance();eta=ans.bill>capB*.998?12.:1.;
   init_future();
   Route root{};root.p[0]=n;copy(best.begin(),best.end(),root.p+1);
   vector<Route> wave(n+1),next;vector<Step> neighbors; 
   for(int e=0;e<=n;e++){
     wave[e]=root; auto& x=wave[e]; x.e=e; x.val={ans.bill,ans.arcs-arc[x.p[e]][x.next(e)]};
   }
   for(int d=1;d<=D&&!wave.empty();d++){
     neighbors.clear();
     for(int i=0;i<(int)wave.size();i++){
       if((i&31)==0&&sec()>deadline)return;
       expand(wave[i],i,k,neighbors,d,noise);
     }
     int count=min<int>(neighbors.size(),4*width);
     if(count<(int)neighbors.size())nth_element(neighbors.begin(),neighbors.begin()+count,neighbors.end());
     sort(neighbors.begin(),neighbors.begin()+count);
     next.clear();++stamp;
     for(int i=0;i<count&&int(next.size())<width;i++){
       auto& t=neighbors[i];if(seen[t.a][t.b]==stamp)continue;
       seen[t.a][t.b]=stamp;next.emplace_back();apply(wave[t.parent],t,next.back());
     }
     wave.swap(next);
   }
 }
 Seq improve(Seq p,double deadline,unsigned long long seed){
   best=p;ans=eval(p);if(!freeRun||ans.bill>capB||n<4||Q+ans.arcs.gain<=0)return best;
   saved=val(ans);rnd.seed(seed);int trial=0;
   while(sec()<deadline-.004){
     double noise=trial?(1000.+(rnd()%12000)):0;
     run(320,trial?14+rnd()%24:20,min(22,n/2),noise,deadline-.003);
     trial++;
   }
   return best;
 }
};
}
