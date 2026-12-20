// Conditional Smith cost of arc contractions, AP decimation and exact scalar tail.
#include "eject_base.hpp"
namespace pool{
using namespace eject;
struct Cell {
 Load a; Seq chain;
};
using P=vector<Cell>;
I64 mn(Load a,Load b){return min(a.tok*b.fee,b.tok*a.fee);}
bool byRatio(Load a,Load b){return a.tok*b.fee<b.tok*a.fee;}
I64 sumMin(Load x,Seq&ix,P&p,Load*prefix){
 int j=lower_bound(ix.begin(),ix.end(),x,[&](int k,Load y){return byRatio(p[k].a,y);})-ix.begin();
 return prefix[j].tok*x.fee+x.tok*(prefix[ix.size()].fee-prefix[j].fee);
}
I64 charge[N][N],cost[N];
void table(P&p,bool verify){
 int m=p.size();Seq ix(m);iota(ix.begin(),ix.end(),0);
 sort(ix.begin(),ix.end(),[&](int x,int y){return byRatio(p[x].a,p[y].a);});
 Load pf[N]={};for(int k=0;k<m;k++)pf[k+1]=pf[k]+p[ix[k]].a;
 for(int i=0;i<m;i++)cost[i]=sumMin(p[i].a,ix,p,pf)-mn(p[i].a,p[i].a);
 for(int i=0;i<m;i++)for(int j=0;j<i;j++){
   Load x=p[i].a,y=p[j].a,z=x+y;
   I64 d=sumMin(z,ix,p,pf)-mn(x,z)-mn(y,z)-cost[i]-cost[j]+mn(x,y);
   charge[i][j]=d+x.tok*y.fee;charge[j][i]=d+y.tok*x.fee;
   if(charge[i][j]<0||charge[j][i]<0)abort();
   if(verify){
     I64 e=-mn(x,y);
     for(int k=0;k<m;k++)if(k!=i&&k!=j){auto w=p[k].a;e+=mn(z,w)-mn(x,w)-mn(y,w);}
     if(e!=d)abort();++cnt;
   }
 }
}
mt19937 rnd(112263);
double target(int x,int y){auto e=arc[x][y];return e.gain-H*e.risk/500000.;}
double weight(Cell&x,Cell&y){return target(x.chain.back(),y.chain.front());}
long long contractions=0,aps=0,tries=0,valids=0;
long double coldBest=-1;
void testCandidate(P&p,Seq ix,bool cold){
 Seq z;for(int i:ix)z.insert(z.end(),p[i].chain.begin(),p[i].chain.end());
 auto a=eval(z);++tries;
 if(a.bill>capB)return;
 ++valids;if(cold)coldBest=max(coldBest,utility(a));
 if(utility(a)>utility(win)){win=a;best=z;++found;}
}
void tail(P&p,bool cold){
 int m=p.size(),full=1<<m;
 vector<double>D(full*m,-1e100);vector<int8_t>par(full*m,-1);
 vector<I64>O(full);
 for(int i=0;i<m;i++)D[(1<<i)*m+i]=0;
 for(int a=1;a<full;a++){
    O[a]=O[a&(a-1)]+p[__builtin_ctz(a)].a.tok;
    for(int b=a;b;b&=b-1){
     int y=__builtin_ctz(b),ym=a^(1<<y);if(!ym)continue;
     double v=-1e100;int j=-1;
     for(int c=ym;c;c&=c-1){
       int x=__builtin_ctz(c);
       double t=D[ym*m+x]+weight(p[x],p[y]);if(t>v){v=t;j=x;}
     }
     D[a*m+y]=v-H*invB*O[ym]*p[y].a.fee;
     par[a*m+y]=j;
    }
 }
 for(int i=0;i<m;i++){
   Seq ix;int k=i;
   for(int a=full-1;a;){ix.push_back(k);int j=par[a*m+k];a^=1<<k;k=j;}
   reverse(ix.begin(),ix.end());testCandidate(p,ix,cold);
 }
}
void contract(P p,double factor,int step,bool verify,bool cold){
 int m=p.size();
 while(m>11||verify&&m>1){
    if(!verify&&sec()>deadline)return;
    table(p,verify);
    auto M=make_shared<astra_inc::Matrix>(m+1);
    for(int i=0;i<m;i++){
      (*M)(i,m)=(*M)(m,i)=0;
      for(int j=0;j<m;j++)if(i!=j){
        double w=weight(p[i],p[j])-factor*H*invB*charge[i][j];
        (*M)(i,j)=llround(clamp(w,-1e10,1e10)*100.);
      }
    }
    ++aps;astra_inc::Assignment a;if(!a.solve(M))abort();
    Seq ix;for(int i=a.mate[m];i!=m;i=a.mate[i])ix.push_back(i);
    if(int(ix.size())==m)testCandidate(p,ix,cold);
    // Each directed edge is valued by a lower bound on its AP deletion cost
    // (row and column minima of unused reduced cost are paid concurrently).
    vector<pair<double,int>> priority;
    for(int i=0;i<m;i++){
      int j=a.mate[i];if(j==m)continue;
      I64 g=1LL<<60,h=g;
      for(int k=0;k<=m;k++){
         if(k!=j&&k!=i){
           g=min(g,a.u[i]+a.v[k]-(*M)(i,k));
           h=min(h,a.u[k]+a.v[j]-(*M)(k,j));
         }
      }
      double noisy=step?min(30000.,abs((double)g+h)*.6+3500.)*(double(int(rnd()%2001)-1000)/1000.):0;
      priority.emplace_back(-(g+h+noisy),i);
    }
    sort(priority.begin(),priority.end());
    Seq seen(m,0);P q;
    int cnt=0;
    for(auto [v,i]:priority){
      int j=a.mate[i];
      if(seen[i]||seen[j])continue;
      seen[i]=seen[j]=1;Cell t=p[i];t.chain.insert(t.chain.end(),p[j].chain.begin(),p[j].chain.end());
      t.a=t.a+p[j].a;q.push_back(move(t));++contractions;
      if(++cnt>=max(1,m/4))break;
    }
    if(!cnt)abort();
    for(int i=0;i<m;i++)if(!seen[i])q.push_back(move(p[i]));
    p.swap(q);m=p.size();
 }
 tail(p,cold);
}
P make(const Seq& path,int cut){
 P p;int m=path.size();Seq edges(m-1);iota(edges.begin(),edges.end(),1);
 if(cut<m){
  vector<double> z(m);for(int i=1;i<m;i++)z[i]=target(path[i-1],path[i])+int(rnd()%40001)-20000;
  sort(edges.begin(),edges.end(),[&](int i,int j){return z[i]<z[j];});
  edges.resize(cut-1);sort(edges.begin(),edges.end());
 }
 edges.push_back(m);int x=0;
 for(int i:edges){Cell t;while(x<i){t.a=t.a+job[path[x]];t.chain.push_back(path[x++]);}p.push_back(move(t));}
 return p;
}
void run(bool verify){
 prep();win=base;best=order;
 if(verify){
   for(int i=0;i<6;i++)contract(make(order,n),.7,i,true,true);
   cerr<<" verified="<<cnt;
 }else if(freeRun){
   int iter=0;
   do{
      bool cold=iter<3;double f[]={1.,.5,.25};
      int k=cold?n:min(n,13+int(rnd()%70));
      contract(make(best,k),f[iter%3],iter>2,false,cold);
      ++iter;
   }while(sec()<deadline&&iter<10000);
   order=best;base=win;
   cerr<<" iter="<<iter<<" cold="<<coldBest;
 }
 cerr<<" aps="<<aps<<" joins="<<contractions<<" tested="<<tries<<" valid="<<valids<<" improves="<<found;
}
}
int main(int argc,char**argv){
 using namespace eject;
 AstraTextReader in;if(argc!=3||!in.load()||!in.finish())return 2;
 order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
 base=eval(order);if(base.bill>capB)return 3;
 long double orig=utility(base);
 deadline=atof(argv[2]);cerr<<fixed<<setprecision(12);
 pool::run(string(argv[2])=="test");
 for(int i:order)cout<<i+1<<" ";cout<<"\n";
 cerr<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}
