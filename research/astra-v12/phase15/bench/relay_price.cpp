// Variable-length, arbitrarily many ordered packets rotated around unfixed gaps.
// Extra-time development mode only. Arc/CDF networks not used by this solver.
#define main archived_joint
#include "../../old/AstraJoint.cpp"
#undef main
using namespace routing;
using I=__int128_t;
namespace packet{
int mu=1; I intbest[Max][Max];

constexpr int K=48;
Seq witness,path,result;
Sol seed;
L H,tot[Max],fee[Max];
int pos[Max],sl[Max][Max],sr[Max][Max],boundL[Max][Max],boundR[Max][Max];
bool rev,interrupted=false;double cutoff;long long trans=0,positive=0,checks=0,states=0;int steps=0;
L linkW[Max+1][Max+1];L billDP[Max][K+1];int backI[Max][K+1],backL[Max][K+1];
I bestDelta=0;long double bestReal=0;int bestK=0;
void prepare(){
 path=witness;if(rev)reverse(path.begin(),path.end());H=max(1,Q+seed.arcs.gain);
 for(int i=0;i<n;i++){int u=path[i];pos[u]=i;tot[i+1]=tot[i]+job[u].tok;fee[i+1]=fee[i]+job[u].fee;}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   Link a=rev?arc[path[j]][path[i]]:arc[path[i]][path[j]];
   linkW[i+1][j]=500000LL*a.gain-H*a.risk;
 }
 for(int i=0;i<n;i++){
   int gap=n,larg=n,e=-1;
   for(int j=i;j<n;j++){
     int u=path[j];
     gap=min(gap,j-(rev?n-1-Hi[u]:Lo[u]));
     larg=min(larg,(rev?n-1-Lo[u]:Hi[u])-j);
     for(int h:(rev?post[u]:pre[u]))if(pos[h]<i)e=max(e,pos[h]);
     sl[i][j+1]=gap;sr[i][j+1]=larg;boundL[i][j+1]=e;
   }
 }
 for(int j=1;j<=n;j++){
   int m=n;
   for(int i=j-1;i>=0;i--){
     int u=path[i];
     for(int h:(rev?pre[u]:post[u]))if(pos[h]>=j)m=min(m,pos[h]);
     boundR[i][j]=m;
   }
 }
}
inline L flipcost(int i,int j,int h){
 L v=(tot[h]-tot[j])*(fee[j]-fee[i])-(fee[h]-fee[j])*(tot[j]-tot[i]);
 return rev?-v:v;
}
void check(int a,int l,int i,int b){
 vector<pair<int,int>>r;
 while(i!=a){
   r.emplace_back(i,b);
   int t=backI[i][b];b=backL[i][b];i=t;
 }
 reverse(r.begin(),r.end());
 Seq s;s.reserve(n);
 auto put=[&](int i,int j){s.insert(s.end(),path.begin()+i,path.begin()+j);};
 put(0,a);int k=a+l;
 for(auto [start,len]:r){put(start,start+len);put(k,start);k=start+len;}
 put(a,a+l);put(k,n);
 if(rev)reverse(s.begin(),s.end());
 ++checks;auto y=eval(s);if(y.bill>capB)return;
 long double z=log1pl((long double)(y.arcs.gain-seed.arcs.gain)/H)-(long double)(y.arcs.risk-seed.arcs.risk)/500000-(long double)(y.bill-seed.bill)/capB;
 if(z>bestReal+1e-17){bestReal=z;result=s;bestK=r.size()+1;}
}
template<bool flat>void solve(int lim){
 using V=conditional_t<flat,L,I>;
 static V dp[Max][K+1];
 const V neg=flat?-V(1LL<<55):-V((I)1<<110);
 const V scale=flat?1:capB,pen=flat?0:500000*V(H)*mu;
 for(int l=1;l<=lim;l++)for(int a=0;a+l<n;a++){
    if(sec()>cutoff){interrupted=true;return;}
    int first=a+l,last=min({n,first+sr[a][first],boundR[a][first]});
    if(last<first+2)continue;
    for(int i=a;i<=last;i++)fill_n(dp[i],lim+1,neg);
    dp[a][l]=-V(linkW[a][a])*scale;billDP[a][l]=0;
    for(int i=a;i<last;i++)for(int h=1;h<=min(lim,last-i);h++){
       V d=dp[i][h];if(d==neg)continue;
       ++states;int p=i+h;
       if(i!=a){
         L df=flat?0:flipcost(a,first,p)+billDP[i][h];
         V delta=d+scale*(linkW[i][a]+linkW[first][p]-linkW[p][p])-(flat?0:pen*flipcost(a,first,p));
         int x=rev?n-p:a,y=rev?n-a:p;
         intbest[x][y]=max(intbest[x][y],I(delta));if(delta>bestDelta)bestDelta=delta;
         if(false&&delta>0&&seed.bill+df<=capB){++positive;check(a,l,i,h);}
       }
       V src=d-scale*linkW[p][p];
       for(int j=p+1;j<last;j++){
         int step=l+j-p;
         if(sl[j][j+1]<step||boundL[j][j+1]>=p)continue;
         V add=src+scale*(linkW[i][j]-linkW[j][j]);
         int kl=max(1,l-sl[p][j]),ku=min({lim,last-j,l+sr[p][j]});
         for(int b=kl;b<=ku;b++){
            int e=j+b;
            if(sl[j][e]<step||boundL[j][e]>=p)break;
            ++trans;
            L c=flat?0:flipcost(p,j,e);
            V nd=add+scale*linkW[e][p]-pen*c;
            if(nd>dp[j][b]){
               dp[j][b]=nd;backI[j][b]=i;backL[j][b]=h;
               billDP[j][b]=billDP[i][h]+c;
            }
         }
       }
    }
 }
}
string showI(I v){if(v<0)return '-'+showI(-v);return (v>=10?showI(v/10):string())+char('0'+v%10);}
}
int main(int ac,char**av){
 using namespace packet;
 if(ac<2)return 1;
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 cutoff=ac>2?atof(av[2]):3.75;int lim=ac>3?clamp(atoi(av[3]),1,K):6;
 ifstream f(av[1]);witness.resize(n);for(int&i:witness){if(!(f>>i))return 3;--i;}
 seed=eval(witness);if(seed.bill>capB||Q+seed.arcs.gain==0)return 4;
 result=witness;
 for(mu=1;mu<=128;mu*=2){
  bestDelta=0;
  for(auto&r:intbest)fill_n(r,n+1,I(0));
  for(bool b:{false,true}){
   rev=b;prepare();if(flat)solve<true>(lim);else solve<false>(lim);if(interrupted)break;
 }
 I vals[Max]={};
 for(int i=0;i<n;i++){
   if(i)vals[i+1]=max(vals[i+1],vals[i]);
   for(int j=i+1;j<=n;j++)vals[j]=max(vals[j],(i?vals[i-1]:0)+intbest[i][j]);
 }
 cerr<<"mu "<<mu<<" complete "<<(!interrupted)<<" maxsingle "<<showI(bestDelta)<<" maxmulti "<<showI(vals[n])<<" L1bound "<<showI(bestDelta+I(500000)*H*(mu-1)*(capB-seed.bill))<<" LMbound "<<showI(vals[n]+I(500000)*H*(mu-1)*(capB-seed.bill))<<" t "<<sec()<<'\n';
 if(interrupted)break;
 }
 for(int i=0;i<n;i++)cout<<result[i]+1<<(i==n-1?'\n':' ');
 cerr<<"{\"improvement\":"<<(double)bestReal<<",\"best_tangent\":"<<showI(bestDelta)<<",\"changed_blocks\":"<<bestK<<",\"iterations\":"<<trans<<",\"states\":"<<states<<",\"accepted_checks\":"<<checks<<",\"complete\":"<<(!interrupted)<<",\"sec\":"<<sec()<<"}\n";
}
