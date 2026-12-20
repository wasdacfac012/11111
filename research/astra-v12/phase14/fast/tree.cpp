// Exact tree-compatible scalar relaxation. No global optimality flag.
// g++ -std=c++17 -O3 -march=native phase14/fast/tree.cpp -o phase14/bin/tree
#define main original_reader_never_run
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/pareto_envelope.hpp"
#include <sys/resource.h>
namespace ordered_tree{
using namespace routing;
using Z=__int128_t;using L=long long;
constexpr Z bot=-(Z(1)<<124);
struct Data{
 int g=0,r=0;L c=0;int id=0;
};
struct DP{
 int b,s;
 vector<Z> score;
 vector<Data> res;
 DP(int l,int len):b(l),s(len),score(len*len,bot),res(len*len){}
 void release(){vector<Z>().swap(score);vector<Data>().swap(res);}
};
struct Node{int a,b;};
vector<Node> arena;
int count=0,orientations=0;
L H,px[Max],py[Max];
Z edge[Max][Max],coeff;
Seq initial,champ;
Sol ev;
Z winlo,winhi;
int mode=0;
double deadline=3.6;
unsigned long long pairsTested=0,updates=0;
bool abortSearch=false;
int topId=-1,improvements=0;
Z top=bot;
string str(Z n){if(n<0)return "-"+str(-n);string s;do{s+=char('0'+n%10);n/=10;}while(n);reverse(s.begin(),s.end());return s;}
long double pts(const Sol& x){return 100.L*(Q+x.arcs.gain)/(Q+100000LL*(n-1))*expl(-1.L*x.bill/capB-1.L*x.arcs.risk/500000);}
void trace(int t,Seq& x){
 if(t<0)x.push_back(-1-t);
 else {trace(arena[t].a,x);trace(arena[t].b,x);}
}
Z W(const Sol& v){return (Z(500000)*v.arcs.gain-Z(H)*v.arcs.risk)*capB-coeff*(v.bill-fixedBill);}
bool check(int g,int r,L c,int id){
 if(c+fixedBill>capB)return false;
 auto in=astra_pareto::exp_interval(c+fixedBill,r,capB);
 if(Z(Q+g)*in.lo<=winhi)return false;
 Seq p;trace(id,p);auto v=eval(p);
 if(v.bill!=c+fixedBill||v.arcs.gain!=g||v.arcs.risk!=r)throw logic_error("tree reconstruction");
 winlo=Z(Q+g)*in.lo;winhi=Z(Q+g)*in.hi;champ=move(p);ev=v;++improvements;return true;
}
void combine(DP& out,DP& a,DP& b){
 ++orientations;
 int s=a.s,t=b.s;
 L cross=(px[a.b+s]-px[a.b])*(py[b.b+t]-py[b.b]);
 Z constant=coeff*cross;
 vector<Z> z(t);vector<int> from(t);vector<int> lv(t);
 for(int i=0;i<s;i++){
   if(!(i&15)&&sec()>deadline){abortSearch=true;return;}
   fill(z.begin(),z.end(),bot);
   for(int p=0;p<s;p++){
      Z h=a.score[i*s+p];if(h==bot)continue;
      auto e=edge[a.b+p]+b.b;
      for(int q=0;q<t;q++)if(h+e[q]>z[q]){z[q]=h+e[q];from[q]=p;}
   }
   fill(lv.begin(),lv.end(),-1);
   int y=(i+a.b-out.b)*out.s+b.b-out.b;
   for(int q=0;q<t;q++)if(z[q]!=bot){
     Z z0=z[q]-constant;
     for(int j=0;j<t;j++)if(b.score[q*t+j]!=bot){
       ++pairsTested;
       Z h=z0+b.score[q*t+j];if(h>out.score[y+j]){out.score[y+j]=h;lv[j]=q;}
     }
   }
   for(int j=0;j<t;j++)if(lv[j]>=0){
     int q=lv[j],p=from[q];auto l=a.res[i*s+p],r=b.res[q*t+j];
     auto e=arc[initial[a.b+p]][initial[b.b+q]];
     Data v{l.g+r.g+e.gain,l.r+r.r+e.risk,l.c+r.c+cross,int(arena.size())};
     if(arena.size()>=10000000){abortSearch=true;return;}
     arena.push_back({l.id,r.id});out.res[y+j]=v;++updates;
     if(out.s==n){
        if(out.score[y+j]>top){top=out.score[y+j];topId=v.id;}
        check(v.g,v.r,v.c,v.id);
     }
   }
 }
}
bool canFlip[Max][Max];int split[Max][Max],earliest[Max][Max],latest[Max][Max];
void build(int b,int s){
 int e=b+s;
 // Necessary for any ordering of these leaves: all releases before end and deadlines after start.
 int lo=0,hi=n-s;
 for(int k=b;k<e;k++){lo=max(lo,Lo[initial[k]]-s+1);hi=min(hi,Hi[initial[k]]);}
 earliest[b][s]=lo;latest[b][s]=hi;
 if(s==1)return;
 int d=s/2;
 if(mode==1&&s>=4){
    int l=(s+2)/3,r=s-l;
    for(int h=l;h<=r;h++)if(edge[b+h-1][b+h]<edge[b+d-1][b+d])d=h;
 }
 int m=b+d;split[b][s]=d;
 bitset<Max> left;
 for(int i=b;i<m;++i)left.set(initial[i]);
 bool can=true;for(int j=m;j<e;j++)if((preds[initial[j]]&left).any()){can=false;break;}
 canFlip[b][s]=can;build(b,d);build(m,s-d);
}
bool solve(int b,int s,int start,DP& out){
 if(abortSearch||start<earliest[b][s]||start>latest[b][s])return false;
 ++count;
 if(s==1){out.score[0]=0;out.res[0].id=-1-initial[b];return true;}
 int d=split[b][s],m=b+d;
 for(int z=0;z<=int(canFlip[b][s])&&!abortSearch;z++){
   int l=z?m:b,u=z?s-d:d,r=z?b:m,v=s-u;
   DP a(l,u),c(r,v);
   if(solve(l,u,start,a)&&solve(r,v,start+u,c))combine(out,a,c);
 }
 return any_of(out.score.begin(),out.score.end(),[](Z x){return x!=bot;});
}
int run(int ac,char**av){
 AstraTextReader input;if(!input.load()||!input.finish()||ac<2)return 2;
 if(n==1&&Q==0)Q=1;
 ifstream f(av[1]);initial.resize(n);
 for(auto&i:initial){if(!(f>>i)||i<1||i>n)return 2;--i;}
 mode=ac>2?atoi(av[2]):0;deadline=ac>3?atof(av[3]):3.6;
 champ=initial;ev=eval(champ);if(ev.bill>capB)return 2;
 auto e=astra_pareto::exp_interval(ev.bill,ev.arcs.risk,capB);
 H=max(1,Q+ev.arcs.gain);winlo=Z(Q+ev.arcs.gain)*e.lo;winhi=Z(Q+ev.arcs.gain)*e.hi;
 coeff=Z(500000)*H;
 Z initialW=W(ev);long double before=pts(ev);
 for(int i=0;i<n;i++){
   px[i+1]=px[i]+job[initial[i]].tok;py[i+1]=py[i]+job[initial[i]].fee;
   for(int j=0;j<n;j++){
     auto a=arc[initial[i]][initial[j]];
     edge[i][j]=(Z(500000)*a.gain-Z(H)*a.risk)*capB;
   }
 }
 build(0,n);DP out(0,n);solve(0,n,0,out);
 if(n==1){top=0;topId=-1-initial[0];}
 L bestBill=0;
 if(!abortSearch){
  Seq q;trace(topId,q);auto u=eval(q);bestBill=u.bill;
  if(u.bill>=INF||W(u)!=top||top<initialW)throw logic_error("wrong scalar");
  if(ac>4){ofstream g(av[4]);for(int j:q)g<<j+1<<" ";g<<"\n";}
 }
 for(int i:champ)cout<<i+1<<' ';cout<<"\n";
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(16)<<"{\"complete_scalar\":"<<!abortSearch<<",\"tree\":"<<mode<<",\"n\":"<<n<<",\"before\":"<<before<<",\"score\":"<<pts(ev)<<",\"margin\":\""<<str(top-initialW)<<"\",\"scalar_bill\":"<<bestBill<<",\"states\":"<<updates<<",\"calls\":"<<count<<",\"joins\":"<<orientations<<",\"comparisons\":"<<pairsTested<<",\"seconds\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
#ifndef ASTRA_TREE_INCLUDED
int main(int ac,char**av){return ordered_tree::run(ac,av);}
#endif
