// Filtered completion over all orders with a known feasible start; maximum assignment dual.
#define main priorjoint
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace stitch{
using namespace routing;
using U=uint64_t;
struct Mask{
 U v[8]={};
 inline bool has(int i)const{return (v[i>>6]>>(i&63))&1;}
 inline void toggle(int i){v[i>>6]^=1ULL<<(i&63);}
 inline bool hit(const Mask&o)const{
    U s=0;for(int a=0;a<8;a++)s|=v[a]&o.v[a];return s;
 }
 bool operator==(const Mask&b)const{return memcmp(v,b.v,64)==0;}
};
struct Node{Mask rem;L val,bill;int last,id;};
struct Child{L rank,val,cost;int i,j;bool operator<(const Child&o)const{return rank<o.rank;}};
Seq anchor,best;long double score=-1;
int low[Max],high[Max],id[Max];Mask req[Max];
L tok[Max],fee[Max],red[Max][Max],mock[Max][Max],H;
long long tries=0,accepted=0,checks=0;
inline long double real(Sol a){return a.bill>capB?-1:100.L*(Q+a.arcs.gain)/max(1,Q+100000*(n-1))*expl(-(long double)a.bill/capB-(long double)a.arcs.risk/500000);}
void setup(bool backward,double policy){
  anchor=best;if(backward)reverse(anchor.begin(),anchor.end());
  H=Q+eval(best).arcs.gain;if(H<=0)throw logic_error("zero");
  Match mat(n+1);for(int i=0;i<n;i++)id[anchor[i]]=i;
  for(int i=0;i<n;i++){
    int x=anchor[i];low[i]=backward?n-1-Hi[x]:Lo[x];high[i]=backward?n-1-Lo[x]:Hi[x];
    req[i]={};for(int v:backward?post[x]:pre[x])req[i].toggle(id[v]);
    tok[i]=backward?job[x].fee:job[x].tok;
    fee[i]=backward?job[x].tok:job[x].fee;
  }
  for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){
     int x=i==n?n:anchor[i],y=j==n?n:anchor[j];
     auto e=backward?arc[y][x]:arc[x][y];
     L gain=upward(Z(T)*e.gain,H)-T/500000*e.risk;
     red[i][j]=-gain;
     if(i<n&&j<n){
        if(max(low[i],low[j]-1)>min(high[i],high[j]-1))continue;
        if(backward)swap(x,y);
        if(preds[x][y]||(succs[x]&preds[y]).any())continue;
     }else if(i==n?low[j]:high[i]!=n-1)continue;
     mat.w[i][j]=gain;
  }
  mat.solve();L sum=0;
  for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){
     red[i][j]-=mat.u[i]+mat.v[j];if((i+1)%(n+1)==j)sum+=red[i][j];
  }
  L lim=llround(max(1LL,sum/(n+1))*policy);
  for(int i=0;i<n;i++)for(int j=i+1;j<=n;j++)mock[i][j]=j==i+1?red[i][j]:min(max(0LL,red[i][j]),lim);
}
vector<unsigned> trace;
void reconstruct(const Node&s,bool rev){
 Seq p;for(int i=s.id;i>=0;){unsigned z=trace[i];p.push_back(anchor[z&511]);i=int(z>>9)-1;}
 reverse(p.begin(),p.end());
 for(int i=0;i<n;i++)if(s.rem.has(i))p.push_back(anchor[i]);
 if(rev)reverse(p.begin(),p.end());
 Sol u=eval(p);++checks;
 if(u.bill!=INF&&u.bill!=s.bill)throw logic_error("wrong bill");
 long double v=real(u);if(v>score){score=v;best=p;}
}
int ord[Max];
void run(int width,double timeout,bool rev,double policy){
  setup(rev,policy);
  trace.clear();trace.reserve(n*width);
  L initial=0;Mask all;
  for(int i=0;i<n;i++)initial+=red[i][i+1],all.toggle(i);
  vector<Node> A,B;A.push_back({all,initial,eval(best).bill,n,-1});
  vector<Child> V;V.reserve(n*width);
  const double fx=T*invB;int hashsize=1;while(hashsize<width*4)hashsize*=2;
  vector<int> m(hashsize,-1);
  for(int t=0;t<n;t++){
    if(sec()>=timeout||A.empty())return;
    V.clear();
    for(int i=0;i<int(A.size());i++){
       auto&s=A[i];int z=0;int due=-1;
       for(int b=0;b<8;b++)for(U w=s.rem.v[b];w;w&=w-1){
          int v=b*64+__builtin_ctzll(w);ord[z++]=v;
          if(high[v]<=t)due=(due==-1&&high[v]==t)?v:-2;
       }
       if(due==-2)continue;
       ord[z]=n;L O=0,P=0;
       for(int l=0;l<z;l++){
          int j=ord[l],k=ord[l+1],p=l?ord[l-1]:n;
          if((due<0||due==j)&&low[j]<=t&&!req[j].hit(s.rem)){
             L c=s.bill+tok[j]*P-fee[j]*O;
             L change=red[s.last][j]-mock[j][k];
             if(l)change+=mock[p][k]-mock[p][j];
             L v=s.val+change;
             L rank=v+llround((c-A[0].bill)*fx);
             if(t+1==n)rank+=red[j][n];
             V.push_back({rank,v,c,i,j});
          }
          O+=tok[j];P+=fee[j];
       }
    }
    tries+=V.size();int keep=min(int(V.size()),width*2);
    if((int)V.size()>keep)nth_element(V.begin(),V.begin()+keep,V.end());
    sort(V.begin(),V.begin()+keep);B.clear();fill(m.begin(),m.end(),-1);
    for(int p=0;p<keep&&(int)B.size()<width;p++){
       auto&r=V[p];auto&s=A[r.i];Mask q=s.rem;q.toggle(r.j);
       U h=r.j*0x1143238f5548c911ULL;for(int b=0;b<8;b++)h=(h^q.v[b])*0x9e3779b97f4a7c15ULL;
       int a=(h>>32)&(hashsize-1);
       while(m[a]>=0&&(B[m[a]].last!=r.j||!(B[m[a]].rem==q)))a=(a+1)&(hashsize-1);
       if(m[a]>=0)continue;
       m[a]=B.size();B.push_back({q,r.val,r.cost,r.j,(int)trace.size()});
       trace.push_back((unsigned(s.id+1)<<9)|unsigned(r.j));
       if(B.size()<=2||t+1==n)reconstruct(B.back(),rev);
    }
    accepted+=B.size();A.swap(B);
  }
}
int solve(int ac,char**av){
 AstraTextReader rd;if(ac<2||!rd.load()||!rd.finish())return 2;
 ifstream f(av[1]);best.resize(n);for(auto&i:best){if(!(f>>i))return 3;--i;}
 score=real(eval(best));if(score<0)return 3;
 int width=ac>2?atoi(av[2]):120;double limit=ac>3?atof(av[3]):3.8;
 int passes=ac>4?atoi(av[4]):2;double policy=ac>5?atof(av[5]):1.;
 if(width<1||width>4500)return 3;
 for(int step=0;step<passes&&sec()+.04<limit;step++){
  long long prev=tries;long double old=score;
  run(width,limit,step&1,policy);
  cerr<<setprecision(12)<<"sweep "<<step<<" "<<tries-prev<<" "<<score-old<<" "<<score<<" "<<sec()<<endl;
 }
 for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(12)<<"final "<<score<<" "<<tries<<" "<<accepted<<" "<<checks<<" "<<sec()<<" "<<ru.ru_maxrss<<endl;return 0;
}
}
int main(int ac,char**av){return stitch::solve(ac,av);}
