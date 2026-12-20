// Exhaustive strict-improvement exclusion at a fixed anchor. n <= 16 only.
#define main archived_joint
#include "../../old/AstraJoint.cpp"
#undef main
using namespace routing;using I=__int128_t;
constexpr I NINF=-(I(1)<<119);
static I tail[1<<16][17];
static L tok[1<<16];
int mask[16],full;Sol sol;int H;L upper;
I edge(int i,int j,L c){return I(capB)*(500000LL*arc[i][j].gain-I(H)*arc[i][j].risk)-I(H)*500000*c;}
I gain(Sol s){return I(capB)*(500000LL*s.arcs.gain-I(H)*s.arcs.risk)-I(H)*500000*s.bill;}
L converted(Sol s){
 return exact::exponential(Q+s.arcs.gain,Q+100000LL*(n-1),-I(s.bill)*500000-I(capB)*s.arcs.risk,I(capB)*500000).hi;
}
long long visited=0,cuts=0,leaves=0;
bool moveok(int s,int t,int j){return !(s>>j&1)&&!(mask[j]&~s)&&t>=Lo[j]&&t<=Hi[j];}
void dfs(int s,int i,Sol partial){
 ++visited;
 if(partial.bill>capB||gain(partial)+tail[s][i]<=gain(sol)){cuts++;return;}
 if(s==full){
    ++leaves;if(Q+partial.arcs.gain>0)upper=max(upper,converted(partial));return;
 }
 int t=__builtin_popcount(s);
 for(int j=0;j<n;j++)if(moveok(s,t,j)){
    dfs(s|1<<j,j,{partial.bill+tok[s]*job[j].fee,partial.arcs+arc[i][j]});
 }
}
int main(int ac,char**av){
 AstraTextReader r;if(ac!=2||!r.load()||!r.finish()||n<2||n>16)return 2;
 Seq w(n);ifstream f(av[1]);for(int&i:w){if(!(f>>i))return 3;--i;}
 sol=eval(w);H=Q+sol.arcs.gain;if(sol.bill>capB||H<=0)return 4;
 upper=converted(sol);full=(1<<n)-1;
 for(int i=0;i<n;i++)for(int j:pre[i])mask[i]|=1<<j;
 for(int s=1;s<=full;s++)tok[s]=tok[s&(s-1)]+job[__builtin_ctz(s)].tok;
 for(int s=full-1;s>=0;s--){
    int t=__builtin_popcount(s);
    for(int i=0;i<=n;i++)if((s==0&&i==n)||(s>>i&1)){
       I best=NINF;
       for(int j=0;j<n;j++)if(moveok(s,t,j)){
          int next=s|1<<j;if(tail[next][j]==NINF)continue;
          best=max(best,edge(i,j,tok[s]*job[j].fee)+tail[next][j]);
       }
       tail[s][i]=best;
    }
 }
 dfs(0,n,{fixedBill,{}});
 cout<<exact::show(upper)<<" "<<visited<<" "<<cuts<<" "<<leaves<<"\n";
}
