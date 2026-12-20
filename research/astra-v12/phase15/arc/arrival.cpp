// Development-only priced arrival exchange. Reads an additional live witness. Intended for 2..16 strong chains.
#define FLOW_LIB
#include "flow.cpp"
#undef main
namespace arcprimal{
using namespace arcflow;
constexpr int Kmax=16;
struct Key{unsigned char v[Kmax];};
struct Label{L u,lb;int item,id,next;unsigned short pred;};
struct Group{Key key; L best; int head; L adjust,rank;};
struct Data{int k1;L delta[256],rise[256],drop[256];};
Data val[Max][Kmax];int req[Max][Kmax];
void prepare(){
 for(int a=0;a<K;a++)for(int b=0;b<K;b++)if(a!=b){
   Path z(a,b);z.prepare();
   for(int u=0;u<z.m;u++){
     int i=C.chains[a][u];Data &r=val[i][b];
     int need=0;for(int v=0;v<z.l;v++)if(C.hardBefore(C.chains[b][v],i))need=v+1;
     req[i][b]=need;
     for(int v=0;v<=z.l;v++){
       int h=u*z.s+v;
       L f=z.suffix[h],g=z.suffix[h+z.s],p=outP[i][b][v],c=ts[i][b].c[v];
       L pre=C.cell(a,b,u,v),nxt=C.cell(a,b,u+1,v);
       r.delta[v]=-inf;r.rise[v]=0;
       if(f<=-inf||g<=-inf||c==inf||p==inf||pre>=INF||nxt>=INF)continue;
       r.delta[v]=g-f-c+p;r.drop[v]=-p;
       r.rise[v]=job[i].tok*C.prices[b][v]+nxt-pre;
       if(r.rise[v]<0)throw logic_error("bill");
     }
   }
 }
}
unsigned int hashkey(Key q){
 uint64_t a,b;memcpy(&a,q.v,8);memcpy(&b,q.v+8,8);
 a=(a*0x9e3779b97f4a7c15ULL)^(b*0x94d049bb133111ebULL);
 a^=a>>29;a*=0xbf58476d1ce4e5b9ULL;return a>>32;
}
struct Set{
 vector<Group> g;vector<Label> d;
 void clear(){g.clear();d.clear();}
};
Seq best;long double bestV=-1e40;
long long ne=0,ns=0;
L paid[Max],boundary[Max];int lnk[Max],rnk[Max];
void initArrival(const Seq&w,Match&ap){
 int prev=n;
 unsigned char cur[Kmax]{};
 L last=0;
 for(int j:w){
    int a=C.lane[j];
    lnk[j]=prev;rnk[prev]=j;rnk[j]=n;
    auto transition=[&](int item){
       if(raw[prev][item]==-inf)return -inf;
       L z=ap.u[prev]+ap.v[item]+raw[prev][item]+last;
       int axis=C.lane[item];
       for(int b=0;b<K;b++)if(axis!=b){
         if(val[item][b].delta[cur[b]]<=-inf)return -inf;
         z+=val[item][b].delta[cur[b]];
       }
       return z;
    };
    L ref=transition(j);
    if(ref>0||ref<=-inf)throw logic_error("reference");
    L alt=-inf;for(int b=0;b<K;b++)if(a!=b&&cur[b]<C.chains[b].size())alt=max(alt,transition(C.chains[b][cur[b]]));
    paid[j]=-ref;boundary[j]=alt==-inf?0:max<L>(0,ref-alt);
    last=0;for(int b=0;b<K;b++)if(a!=b)last+=val[j][b].drop[cur[b]];
    cur[a]++;prev=j;
 }
}
L search(Match&ap,int width,double limit){
 int Lg=1;while(Lg<width*K*2)Lg*=2;
 vector<int> hash(Lg,-1),order;order.reserve(width*K);
 vector<unsigned short> trace((n+1)*width*K);
 Set s[2];for(int i=0;i<2;i++)s[i].g.reserve(width*K),s[i].d.reserve(width*K);
 L ub=ap.score+flowBound();
 s[0].g.push_back({{},ub,0});s[0].d.push_back({ub+ap.u[n],fixedBill+C.initialRemaining,n,0,-1,0});
 Seq fixed(K);for(int b=0;b<K;b++)fixed[b]=C.chains[b].size();
 for(int t=0;t<n;t++){
   auto&u=s[t&1];auto&v=s[1-(t&1)];v.clear();fill(hash.begin(),hash.end(),-1);
   if(t%8==0&&sec()>limit)return -inf;
   ns+=u.g.size();
   for(int ig=0;ig<(int)u.g.size();ig++){
     auto&p=u.g[ig];Key key=p.key;int must=-1;bool dead=false;
     int next[Kmax];
     for(int a=0;a<K;a++){
        int w=key.v[a];next[a]=w==fixed[a]?-1:C.chains[a][w];
        if(next[a]>=0&&Hi[next[a]]<=t){
           if(must!=-1||Hi[next[a]]<t){dead=true;break;}
           must=a;
        }
     }
     if(dead)continue;
     for(int a=0;a<K;a++){
       int j=next[a];if(j<0||(must!=-1&&a!=must)||Lo[j]>t)continue;
       L gain=ap.v[j],rise=0,drop=ap.u[j];bool ok=true;
       for(int b=0;b<K;b++)if(a!=b){
          int w=key.v[b];auto&r=val[j][b];
          if(w<req[j][b]||r.delta[w]<=-inf){ok=false;break;}
          gain+=r.delta[w];rise+=r.rise[w];drop+=r.drop[w];
       }
       if(!ok)continue;
       L z=-inf,lb=0;int old=-1;
       for(int e=p.head;e>=0;e=u.d[e].next){
         auto&d=u.d[e];int i=d.item;
         if(raw[i][j]==-inf||d.lb+rise>capB)continue;
         L h=d.u+raw[i][j]+gain;
         if(h>z)z=h,lb=d.lb+rise,old=d.id;
       }
       if(old<0)continue;
       if(z>p.best)throw logic_error("nonmonotone primal");
       ++key.v[a];int h=hashkey(key)&(Lg-1);
       while(hash[h]>=0&&memcmp(&key,&v.g[hash[h]].key,sizeof(key)))h=(h+1)&(Lg-1);
       if(hash[h]<0){
         auto taken=[&](int a){return key.v[C.lane[a]]>C.offset[a];};
         L change=paid[j];
         if(lnk[j]!=n)change+=taken(lnk[j])?boundary[j]:-boundary[j];
         if(rnk[j]!=n)change+=taken(rnk[j])?boundary[rnk[j]]:-boundary[rnk[j]];
         hash[h]=v.g.size();v.g.push_back({key,-inf,-1,p.adjust+change,-inf});
       }
       --key.v[a];
       auto&node=v.g[hash[h]];
       v.d.push_back({z+drop,lb,j,a,node.head,(unsigned short)(ig*16+old)});
       node.head=v.d.size()-1;node.best=max(node.best,z);
       L rank=z+node.adjust;
       if(rnk[j]!=n&&key.v[C.lane[rnk[j]]]<=C.offset[rnk[j]])rank+=boundary[rnk[j]];
       node.rank=max(node.rank,rank);
     }
   }
   ne+=v.d.size();if(v.g.empty())return -inf;
   if((int)v.g.size()>width){
     nth_element(v.g.begin(),v.g.begin()+width,v.g.end(),[](const auto&a,const auto&b){return a.rank>b.rank;});
     v.g.resize(width);
   }
   for(size_t i=0;i<v.g.size();i++){
      for(int e=v.g[i].head;e>=0;e=v.d[e].next){
        auto&d=v.d[e];trace[((t+1)*width+i)*K+d.id]=d.pred;
      }
   }
 }
 auto&u=s[n&1];if(u.g.size()!=1)throw logic_error("terminal");
 L bestFinal=-inf;
 for(int e=u.g[0].head;e>=0;e=u.d[e].next){
   auto&d=u.d[e];if(raw[d.item][n]==-inf)continue;
   Seq path(n);int id=d.id,ig=0;auto count=fixed;
   for(int t=n;t>0;t--){
      path[t-1]=C.chains[id][--count[id]];
      int h=trace[(t*width+ig)*K+id];ig=h/16;id=h%16;
   }
   auto r=eval(path);if(r.bill>capB||r.bill!=d.lb)throw logic_error("invalid");
   L z=d.u+ap.v[n];
   if(z<downward(Z(T)*r.arcs.gain,H)-L(T/500000)*r.arcs.risk-upward(Z(T)*r.bill,capB))throw logic_error("telescope");
   bestFinal=max(bestFinal,z);
   long double v=100.L*(Q+r.arcs.gain)/(Q+100000LL*(n-1))*expl(-(long double)r.arcs.risk/500000-(long double)r.bill/capB);
   if(v>bestV)bestV=v,best=path;
 }
 return bestFinal;
}
int run2(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 int width=argc>1?stoi(argv[1]):1024,passes=argc>2?stoi(argv[2]):2;
 double limit=argc>3?stod(argv[3]):3.95;
 H=Q+(argc>4?stoi(argv[4]):65000)*(n-1);if(H<10000||width<=0||width>4096)return 3;
 if(argc<6)return 2;
 Seq anchor(n);ifstream wi(argv[5]);for(int&i:anchor){if(!(wi>>i)||i<1||i>n)return 2;--i;}
 auto sol=eval(anchor);if(sol.bill>capB)return 2;
 best=anchor;bestV=100.L*(Q+sol.arcs.gain)/(Q+100000LL*(n-1))*expl(-(long double)sol.arcs.risk/500000-(long double)sol.bill/capB);
 H=Q+sol.arcs.gain;if(H<10000)return 3;
 Match ap(n+1);build(ap);if(K>Kmax)return 3;
 for(auto&lane:C.chains)if(lane.size()>255)return 3;
 for(int t=0;t<passes;t++)sweep(ap,t%2,t/2);
 ap.solve();prepare();initArrival(anchor,ap);double before=sec();
 L ff=search(ap,width,limit);
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(12)<<"{\"n\":"<<n<<",\"k\":"<<K<<",\"score\":"<<(best.empty()?0:bestV)<<",\"upper\":"<<exact::show(exact::ub(H,ap.score+flowBound()))<<",\"terminal\":"<<ff<<",\"prep\":"<<before<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<",\"states\":"<<ns<<",\"edges\":"<<ne<<"}\n";
 if(best.empty())return 4;
 for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');return 0;
}
}
int main(int ac,char**av){try{return arcprimal::run2(ac,av);}catch(const length_error&){return 3;}}
