// Residual incoming and outgoing row deletion forecasts for interval ideals.
// Only a candidate search, no global certificates are inferred.
#define main previous_joint_internal
#include "../../old/AstraJoint.cpp"
#undef main
namespace horizon {
using namespace routing;
using U=uint64_t;
constexpr int W=64;
U bit(int i){return U(1)<<i;}
int fst(U b){return __builtin_ctzll(b);}
#define EACH(it,x,s) for(U it=(s),x=0; it && ((x=fst(it)),true); it&=it-1)
struct State{ U m; double v; int last,idx; };
struct Move{ U m; float val; int id; };
struct ArcInfo{U req;float val;int h;};
struct Price{
 ArcInfo a[66]; int sz;
 void add(U b,float val,int h){a[sz++]={b,val,h};}
 inline float best(U m)const{
  auto p=a;while(!(p->req&m)&&p->req)++p;return p->val;
 }
 inline float first(U m,float *inc)const{
  auto p=a;while(!(p->req&m)&&p->req)++p;
  if(p->req){auto q=p+1;while(!(q->req&m)&&q->req)++q;inc[p->h]+=q->val-p->val;}
  return p->val;
 }
};
const double Scale=1e9;
const float BIG=1e8f;
float red[Max][Max];
double cost[Max][Max],rho[Max][Max];
struct Layer{
 int id[W],k;U mask,fresh,due,pred[W];
 U disabled[W];
 double charge[W][8][256],external[W];
 float incoming[W],delta[W],offset[W];
 struct Term{Price in,out;int b;};
 Term a[Max];int m;
 void setup(int t,int *pos){
   m=0;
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
   for(int i=0;i<n;i++)if(Hi[i]>=t){
     Term &v=a[m];v.b=Lo[i]<=t?pos[i]:-1;
     auto list=[&](Price &p,bool rev){
       p.sz=0;
       float r=rev?(t==0?red[n][i]:BIG):red[i][n];
       for(int j=0;j<n;j++)if(Lo[j]>t)r=min(r,rev?red[j][i]:red[i][j]);
       EACH(it,b,mask){int j=id[b];float w=rev?red[j][i]:red[i][j];if(w<r)p.add(bit(b),w,b);}
       sort(p.a,p.a+p.sz,[](ArcInfo x,ArcInfo y){return x.val<y.val;});
       p.add(0,r,-1);
     };
     list(v.in,true);list(v.out,false);
     if(v.b>=0||v.in.sz>1||v.out.sz>1)m++;
   }
 }
 inline double extra(int b,U x){
   auto &C=charge[b];double s=external[b];for(int z=0;z<k;z++,x>>=8)s+=C[z][(unsigned char)x];return s;
 }
 inline float potential(U x){
  memset(delta,0,sizeof delta);float o=0;
  for(int h=0;h<m;h++){
    Term&f=a[h];if(f.b>=0&&!(x&bit(f.b)))continue;
    float I=f.in.best(x),O=f.out.first(x,delta);o+=I+O;
    if(f.b>=0)delta[f.b]-=I;
  }
  return o;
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
#include "survive.inc"
double score(Sol s){return s.bill<=capB?100.*(Q+s.arcs.gain)/(Q+100000LL*(n-1))*exp(-s.bill*invB-s.arcs.risk/500000.):0.;}
Seq best;
double high=-1;
void take(Seq p){Sol s=eval(p);if(s.bill<=capB&&score(s)>high){high=score(s);best=p;}}
struct Entry{int stamp=-1,uid;};
uint64_t mix(U x){x^=x>>29;x*=0xdaba0b6eb09322e3ULL;return x^(x>>31);}
long long expansions,ns;
bool run(int maxwidth,double h,double mu,double weight,double end){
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
int main(int argc,char**argv){
 using namespace horizon;
 AstraTextReader r;if(!r.load()||!r.finish())return 2;
 if(n==1&&Q==0)Q=1;
 double ts=argc>1?atof(argv[1]):3.97;
 int width=argc>2?atoi(argv[2]):40000;
 posterior::variant=0;posterior::temp=.085;
 if(!init()||width>50000||width<=0)return 3;
 bool done=false;
 try{
   bool start=run(600,max(1.,Q+65000.*(n-1)),1,0,ts*.22);
   double H=best.empty()?max(1.,Q+65000.*(n-1)):max(1,Q+eval(best).arcs.gain);
   posterior::temp=.085; if(sec()+.28<ts)done=run(width,H,1,0,ts);
 }catch(const exception& ex){cerr<<ex.what()<<" ";}
 cerr<<setprecision(12)<<colcount<<" "<<expansions<<" "<<ns<<" "<<sec()<<" "<<done<<" "<<high<<"\n";
 if(best.empty())return 4;
 for(int i:best)cout<<i+1<<" ";
 cout<<'\n';
}
