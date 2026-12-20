namespace horizon {
using namespace routing;
using U=uint64_t;
constexpr int W=64;
U bit(int i){return U(1)<<i;}
int fst(U b){return __builtin_ctzll(b);}
#define EACH(it,x,s) for(U it=(s),x=0; it && ((x=fst(it)),true); it&=it-1)
struct State{ U m; double v; int last,idx; };
struct Move{ U m; float val; int id; };
const double Scale=1e9;
const float BIG=1e8f;
float red[Max][Max];
double cost[Max][Max],rho[Max][Max];
struct Layer{
 int id[W],k;U mask,fresh,due,pred[W];
 U disabled[W];
 double charge[W][8][256],external[W];
 float incoming[W],delta[W],offset[W];
 void setup(int t,int *pos){
   EACH(it,b,mask){
     int i=id[b];U f=0;
     EACH(tt,c,mask)if(preds[i][id[c]])f|=bit(c);
     pred[b]=f;
     external[b]=0;
     for(int j=0;j<n;j++)if(Lo[j]>t)external[b]+=rho[i][j];
     for(int z=0;z<k;z++){
       auto q=charge[b][z]; q[0]=0;
       for(int d=1;d<256;d++){int c=z*8+fst(d);q[d]=q[d&(d-1)]+((mask&bit(c))?rho[i][id[c]]:0);}
     }
   }
 }
 inline double extra(int b,U x){
   auto &C=charge[b];double s=external[b];for(int z=0;z<k;z++,x>>=8)s+=C[z][(unsigned char)x];return s;
 }
}ly;
int pos[Max];U alive[Max],newbit[Max],due[Max];int slot[Max][W];
int colcount=0;
bool init(){
  U used=0;
  for(int t=0;t<n;t++){
    for(int i=0;i<n;i++)if(Lo[i]==t){
     if(used==~U(0))return false;
     pos[i]=fst(~used);used|=bit(pos[i]);colcount=max(colcount,pos[i]+1);
     newbit[t]|=bit(pos[i]);due[Hi[i]]|=bit(pos[i]);
    }
    alive[t]=used;
    for(int i=0;i<n;i++)if(Lo[i]<=t&&Hi[i]>=t)slot[t][pos[i]]=i;
    used&=~due[t];
  }
  return true;
}
void prepare(double H,double mu){
 Match ap(n+1);
 for(int i=0;i<n;i++){
   if(!Lo[i])ap.w[n][i]=0;
   if(Hi[i]==n-1)ap.w[i][n]=0;
   for(int j=0;j<n;j++)if(i!=j){
     if(!preds[i][j]&&Hi[j]>Lo[i]&&Lo[j]<=Hi[i]+1&&!(preds[j]&succs[i]).any()){
      auto z=arc[i][j];ap.w[i][j]=llround(Scale*(z.gain/H-z.risk/500000.));
     }
     rho[i][j]=preds[j][i]||Hi[i]<=Lo[j]?0:Scale*mu*invB*double(max(0LL,-flip(job[i],job[j])));
   }
 }
 ap.solve();
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)red[i][j]=cost[i][j]=ap.w[i][j]==-inf?BIG:-ap.w[i][j]-ap.u[i]-ap.v[j];
}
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

double score(Sol s){return s.bill<=capB?100.*(Q+s.arcs.gain)/(Q+100000LL*(n-1))*exp(-s.bill*invB-s.arcs.risk/500000.):0.;}
Seq best;
double high=-1;
void take(Seq p){Sol s=eval(p);if(s.bill<=capB&&score(s)>high){high=score(s);best=p;}}
struct Entry{int stamp=-1,uid;};
uint64_t mix(U x){x^=x>>29;x*=0xdaba0b6eb09322e3ULL;return x^(x>>31);}
long long expansions,ns;
bool run(int maxwidth,double h,double mu,double /* legacyWeight */,double end){
 prepare(h,mu);posterior::learn(Scale/n*posterior::temp,90);
 int hs=1;while(hs<maxwidth*3)hs*=2;
 if(hs>8388608)return false;
 vector<Entry>map(hs);vector<int>link(maxwidth);vector<int>uniq(maxwidth);vector<Move>next;next.reserve(maxwidth*4);vector<uint32_t>ptr;int offset[Max];ptr.reserve(n*maxwidth);
 vector<State>states{{0,0,n,-1}};
 double first=sec();
 for(int t=0;t<n;t++){
  if(sec()>end)return false;
  ly.mask=alive[t];ly.fresh=newbit[t];ly.due=due[t];ly.k=(colcount+7)/8;
  memcpy(ly.id,slot[t],sizeof ly.id);ly.setup(t,pos);posterior::start(t);next.clear();
  EACH(ia,bb,ly.mask)for(int h=0;h<ly.k;h++)for(int j=0;j<256;j++)posterior::lookup[bb][h][j]+=ly.charge[bb][h][j];
  int ng=0;
  for(int i=0;i<(int)states.size();i++){
    U x=states[i].m;
    int z=mix(x)&(hs-1);while(map[z].stamp==t&&states[map[z].uid].m!=x)z=(z+1)&(hs-1);
    if(map[z].stamp!=t)uniq[ng++]=z,link[i]=-1;else link[i]=map[z].uid;
    map[z]={t,i};
  }
  int upto=maxwidth;
  if(t>=10&&sec()-first>.02){
    double rate=expansions/(sec()-first);
    upto=max(80,min(maxwidth,int((end-sec())*rate*.85/(n-t))));
    upto=min(maxwidth,upto);
  }
  float cut=1e34f;
  for(int g=0;g<ng;g++){
   int i=map[uniq[g]].uid;U x=states[i].m|ly.fresh;U force=x&ly.due;if(force&(force-1))continue;
   U available=force?force:x;
   EACH(it,b,available){
     if(ly.pred[b]&x)continue;
     int j=ly.id[b],winner=i;U na=x^bit(b);
     double val=states[i].v+cost[states[i].last][j];
     for(int a=link[i];a>=0;a=link[a]){
       double nv=states[a].v+cost[states[a].last][j];
       if(nv<val)val=nv,winner=a;
     }
     double y=posterior::base[t][b]+ly.external[b];auto m=posterior::lookup[b];
     for(int h=0;h<ly.k;h++)y+=m[h][(unsigned char)(x>>(8*h))];
     float w=val+y;
     if(w<cut)next.push_back({na,w,int(winner*64+b)});
   }
   if(next.size()>size_t(3*upto)){
     nth_element(next.begin(),next.begin()+upto,next.end(),[](auto&a,auto&b){return a.val<b.val;});
     cut=next[upto].val;next.resize(upto);
   }
  }
  ns+=ng;
  expansions+=states.size();
  if(next.empty())return false;
  if((int)next.size()>upto){
   nth_element(next.begin(),next.begin()+upto,next.end(),[](auto &a,auto &b){return a.val<b.val;});
   next.resize(upto);
  }
  offset[t]=ptr.size();vector<State> other;other.reserve(next.size());
  for(auto &a:next){
   int i=a.id>>6,b=a.id&63;int j=ly.id[b];State&s=states[i];
   double v=s.v+cost[s.last][j]+ly.extra(b,a.m);
   ptr.push_back(((s.idx+1u)<<9)|j);
   other.push_back({a.m,v,j,int(other.size())});
  }
  states.swap(other);
 }
 for(auto &s:states){
  int i=s.idx;Seq path(n);for(int j=n-1;j>=0;j--){auto v=ptr[offset[j]+i];path[j]=v&511;i=int(v>>9)-1;}
  take(path);
 }
 return true;
}
}

#undef EACH
namespace horizon {
bool applies(){
 if(n<=64||!init())return false;
 __int128 worst=fixedBill;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
  I64 d=job[i].tok*job[j].fee,u=job[j].tok*job[i].fee;
  worst+=preds[j][i]||Hi[i]<=Lo[j]?d:preds[i][j]||Hi[j]<=Lo[i]?u:max(d,u);
 }
 return worst<=capB;
}
void candidate(double limit){
 int width=40000;
 posterior::variant=0;posterior::temp=.085;
 try{
   run(600,max(1.,Q+65000.*(n-1)),1,0,min(.66,limit*.22));
   if(best.empty())return;
   double H=max(1,Q+eval(best).arcs.gain);
   posterior::temp=.085;
   if(sec()+.40<limit)run(width,H,1,0,limit);
 }catch(const exception& e){cerr<<"horizon "<<e.what()<<"\n";}
}
}
