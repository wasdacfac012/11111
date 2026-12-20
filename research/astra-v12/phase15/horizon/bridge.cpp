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
const float BIG=1e7f;
float red[Max][Max];
double cost[Max][Max],rho[Max][Max];
struct Layer{
 int id[W],k;U mask,fresh,due,pred[W];
 U disabled[W];
 double charge[W][8][256],external[W];
 float incoming[W],delta[W],outgoing[W]; int more[W],kmore;U nextD,extraPred[W];
 float before[W];int rank;
 float bridge(int b,U ready,U x){
   if(rank+1==n)return red[id[b]][n]-.5f*outgoing[b];
   int i=id[b]; float m=BIG;
   U active=ready&~bit(b),rest=x&disabled[b];
   EACH(we,c,rest)if(!(pred[c]&(x^bit(b))))active|=bit(c);
   if(nextD&x&~bit(b))active&=nextD;
   EACH(it,c,active) m=min(m,red[i][id[c]]-.5f*incoming[c]);
   if(!(nextD&x&~bit(b)))for(int a=0;a<kmore;a++)if(!(extraPred[a]&(x^bit(b))))m=min(m,red[i][more[a]]-.5f*before[a]);
   return m-.5f*outgoing[b];
 }
 struct Term{Price in,out;int b;};
 Term a[Max];int m;
 void setup(int t,int *pos){
   m=0;rank=t;nextD=0;kmore=0;
   for(int j=0;j<n;j++)if(Lo[j]==t+1){
    int a=kmore++;more[a]=j;extraPred[a]=0;before[a]=0;
    EACH(it,b,mask)if(preds[j][id[b]])extraPred[a]|=bit(b);
   }
   EACH(it,b,mask){
     int i=id[b];U f=0;
     EACH(tt,c,mask)if(preds[i][id[c]])f|=bit(c);
     pred[b]=f;disabled[b]=0;
     EACH(jt,c,mask)if(preds[id[c]][i])disabled[b]|=bit(c);
     if(Hi[i]==t+1)nextD|=bit(b);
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
    if(f.b>=0){delta[f.b]-=I;incoming[f.b]=I;outgoing[f.b]=O;}
  }
  return o;
 }
}ly;
int pos[Max];U alive[Max],newbit[Max],due[Max];int slot[Max][W];
int colcount=0;
int mode=1;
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
double score(Sol s){return s.bill<=capB?100.*(Q+s.arcs.gain)/(Q+100000LL*(n-1))*exp(-s.bill*invB-s.arcs.risk/500000.):0.;}
Seq best;
double high=-1;
void take(Seq p){Sol s=eval(p);if(s.bill<=capB&&score(s)>high){high=score(s);best=p;}}
struct Entry{int stamp=-1,uid;};
uint64_t mix(U x){x^=x>>29;x*=0xdaba0b6eb09322e3ULL;return x^(x>>31);}
long long expansions,ns;
bool run(int maxwidth,double h,double mu,double weight,double end){
 prepare(h,mu);
 int hs=1;while(hs<maxwidth*colcount*2)hs*=2;
 if(hs>8388608)return false;
 vector<Entry>map(hs);vector<Move>next;next.reserve(maxwidth*colcount);vector<uint32_t>ptr;ptr.reserve(n*maxwidth);
 vector<State>states{{0,0,n,-1}};
 for(int t=0;t<n;t++){
  if(sec()>end)return false;
  ly.mask=alive[t];ly.fresh=newbit[t];ly.due=due[t];ly.k=(colcount+7)/8;
  memcpy(ly.id,slot[t],sizeof ly.id);ly.setup(t,pos);next.clear();
  float threshold=1e25;
  for(int i=0;i<(int)states.size();i++){
   State s=states[i];U x=s.m|ly.fresh;U force=x&ly.due;if(force&(force-1))continue;
   U ready=0;
   EACH(vv,bb,x)if(!(ly.pred[bb]&x))ready|=bit(bb);
   U available=force?(force&ready):ready;float pot=weight?ly.potential(x):0;
   EACH(it,b,available){
     if(ly.pred[b]&x)continue;
     int j=ly.id[b];U na=x^bit(b);
     float w=s.v+cost[s.last][j]+ly.extra(b,x)+weight*(pot+ly.delta[b]);
     if(w>threshold)continue;
     if(mode)w+=ly.bridge(b,ready,x);
     if(w>threshold)continue;
     int z=mix(x^(0xd2b74407b1ce6e93ULL*(b+1)))&(hs-1);int id=i*64+b;
     while(true){
      auto &d=map[z]; if(d.stamp!=t){d.stamp=t;d.uid=next.size();next.push_back({na,w,id});break;}
      auto &a=next[d.uid];
      if(a.m==na&&(a.id&63)==int(b)){if(w<a.val){a.val=w;a.id=id;}break;}
      z=(z+1)&(hs-1);
     }
     ns++;
   }
   if((i&511)==511&&next.size()>(size_t)maxwidth*2){
     vector<float> vals;vals.reserve(next.size());
     for(auto &v:next)vals.push_back(v.val);
     nth_element(vals.begin(),vals.begin()+maxwidth,vals.end());
     threshold=vals[maxwidth];
   }
  }
  expansions+=states.size();
  if(next.empty())return false;
  if((int)next.size()>maxwidth){
   nth_element(next.begin(),next.begin()+maxwidth,next.end(),[](auto &a,auto &b){return a.val<b.val;});
   next.resize(maxwidth);
  }
  vector<State> other;other.reserve(next.size());
  for(auto &a:next){
   int i=a.id>>6,b=a.id&63;int j=ly.id[b];State&s=states[i];
   double v=s.v+cost[s.last][j]+ly.extra(b,a.m);
   ptr.push_back(((s.idx+1u)<<9)|j);
   other.push_back({a.m,v,j,int(ptr.size())-1});
  }
  states.swap(other);
 }
 for(auto &s:states){
  int i=s.idx;Seq path(n);for(int j=n-1;j>=0;j--){path[j]=ptr[i]&511;i=int(ptr[i]>>9)-1;}
  take(path);
 }
 return true;
}
}
int main(int argc,char**argv){
 using namespace horizon;
 AstraTextReader r;if(!r.load()||!r.finish())return 2;
 if(n==1&&Q==0)Q=1;
 int width=argc>1?atoi(argv[1]):7000;double weight=argc>2?atof(argv[2]):.5;
 double H=argc>3?atof(argv[3]):Q+71000.*(n-1);
 double secmax=argc>4?atof(argv[4]):3.95;
 mode=argc>5?atoi(argv[5]):1;
 if(!init()||n*width>8200000||width<=0)return 3;
 bool done=run(width,max(H,1.),1,weight,secmax);
 cerr<<setprecision(12)<<colcount<<" "<<expansions<<" "<<ns<<" "<<sec()<<" "<<done<<" "<<high<<"\n";
 if(best.empty())return 4;
 for(int i:best)cout<<i+1<<" ";
 cout<<'\n';
}
