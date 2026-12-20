// Future visit probabilities conditional on crossing each state; no external paths.
namespace posterior {
using namespace routing;
struct Lyr{vector<int> idx; vector<double> kernel;double forward[64],back[64];};
Lyr layer[Max];
double theta[Max],u[Max],v[Max],e[Max][Max],beta[Max][Max];
float price[Max][W][W],base[Max][W],lookup[W][8][256];
double temp;
int variant=0;
double derivative(const vector<double>& x,vector<double> &g){
 double loss=0;
 for(int i=0;i<n;i++){u[i]=exp(clamp(-x[i]/temp,-80.,80.));loss+=x[i];}
 g.assign(n,1.);
 for(int t=0;t<n;t++){
  auto &s=layer[t];int l=s.idx.size();
  auto z=s.forward;fill_n(z,l,0.);
  if(!t){for(int j=0;j<l;j++)z[j]=e[n][s.idx[j]];}
  else{
   auto &a=layer[t-1];auto mat=s.kernel.data();
   for(int i=0;i<(int)a.idx.size();i++){
    double prev=a.forward[i];
    for(int j=0;j<l;j++)z[j]+=prev*mat[j];
    mat+=l;
   }
  }
  double sum=0;
  for(int j=0;j<l;j++)sum+=(z[j]*=u[s.idx[j]]);
  if(!(sum>1.e-200&&sum<1e200))return 1e60;
  loss+=temp*log(sum);
  for(int j=0;j<l;j++)z[j]/=sum;
 }
 double tmp[W];
 for(int t=n-1;t>=0;t--){
  auto &a=layer[t];auto y=a.back;int m=a.idx.size();
  if(t==n-1){for(int i=0;i<m;i++)y[i]=e[a.idx[i]][n];}
  else {
   auto &s=layer[t+1];auto p=s.kernel.data();int l=s.idx.size();
   for(int j=0;j<l;j++)tmp[j]=u[s.idx[j]]*s.back[j];
   for(int i=0;i<m;i++){double r=0;for(int j=0;j<l;j++)r+=tmp[j]*p[j];y[i]=r;p+=l;}
  }
  double sum=0;for(int i=0;i<m;i++)sum+=a.forward[i]*y[i];
  if(!(sum>1.e-200&&sum<1.e200))return 1.e60;
  if(t==n-1)loss+=temp*log(sum);
  for(int i=0;i<m;i++){y[i]/=sum;g[a.idx[i]]-=a.forward[i]*y[i];}
 }
 return loss;
}
void learn(double tau,int its){
 temp=tau;
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)e[i][j]=cost[i][j]>=BIG?0:exp(max(-120.,-cost[i][j]/temp));
 for(int t=0;t<n;t++){
  auto &s=layer[t];s.idx.clear();s.kernel.clear();
  EACH(it,b,alive[t])s.idx.push_back(slot[t][b]);
  if(t)for(int i:layer[t-1].idx)for(int j:s.idx)s.kernel.push_back(e[i][j]);
 }
 using Vec=vector<double>;
 Vec x(n),g,g1,p,z(n);
 struct Pair{Vec s,y;double a,b;};deque<Pair> mem;
 auto dot=[](const Vec&a,const Vec&b){return inner_product(a.begin(),a.end(),b.begin(),0.);};
 double loss=derivative(x,g),scale=temp;
 for(int it=0;it<its&&loss<1e50;it++){
   p=g;
   for(auto q=mem.rbegin();q!=mem.rend();++q){
    q->a=q->b*dot(q->s,p);for(int i=0;i<n;i++)p[i]-=q->a*q->y[i];
   }
   for(double&v:p)v*=scale;
   for(auto&q:mem){
     double a=q.a-q.b*dot(q.y,p);for(int i=0;i<n;i++)p[i]+=a*q.s[i];
   }
   double step=1,descent=dot(p,g),nv=0;
   if(descent<1e-6)break;
   while(step>1.e-7){
    for(int i=0;i<n;i++)z[i]=clamp(x[i]-p[i]*step,-60*temp,60*temp);
    nv=derivative(z,g1);
    if(nv<=loss-1e-5*descent*step)break;
    step*=.5;
   }
   if(step<=1.e-7)break;
   Pair q{Vec(n),Vec(n),0,0};
   for(int i=0;i<n;i++){q.s[i]=z[i]-x[i];q.y[i]=g1[i]-g[i];}
   double sy=dot(q.y,q.s);
   if(sy>1.e-12){
    q.b=1./sy;scale=sy/dot(q.y,q.y);
    mem.push_back(move(q));if(mem.size()>12)mem.pop_front();
   }
   swap(x,z);swap(g,g1);loss=nv;
 }
 if(derivative(x,g)>1.e50)throw runtime_error("conditioning");
 static float A[2][W][Max];
 memset(A,0,sizeof A);
 for(int t=n-1;t>=0;t--){
  auto&s=layer[t];auto a=A[t%2],b=A[1-t%2];
  for(int h=0;h<(int)s.idx.size();h++){
   int j=s.idx[h],r=pos[j];fill_n(a[r],n,0.f);
   if(t+1<n){
    auto&d=layer[t+1];double sum=0;
    for(int l=0;l<(int)d.idx.size();l++){int i=d.idx[l];sum+=e[j][i]*u[i]*d.back[l];}
    for(int l=0;l<(int)d.idx.size();l++){
     int i=d.idx[l];float prob=e[j][i]*u[i]*d.back[l]/max(1.e-80,sum);
     if(prob<1.e-10)continue;
     float *y=b[pos[i]];
     for(int k=0;k<n;k++)a[r][k]+=prob*y[k];
     a[r][i]+=prob*(variant==1?1:1-y[i]);
    }
   }
   base[t][r]=-temp*log(max(s.back[h],1.e-12));
   for(int i:s.idx){
    double q=clamp(double(a[r][i]),1.e-6,1.);
    double term=-x[i];
    if(variant!=2)term-=temp*log(q);
    price[t][r][pos[i]]=i==j?0:term;
   }
  }
 }
}
void start(int t){
 EACH(it,b,alive[t]){
  for(int a=0;a<ly.k;a++){
   auto r=lookup[b][a];r[0]=0;
   for(int v=1;v<256;v++)r[v]=r[v&(v-1)]+price[t][b][a*8+fst(v)];
  }
 }
}
inline double evalSuffix(int t,int b,U x){
 double u=base[t][b];for(int a=0;a<ly.k;a++,x>>=8)u+=lookup[b][a][(unsigned char)x];
 return u;
}
}
