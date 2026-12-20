// Variable-length, arbitrarily many ordered packets rotated around unfixed gaps.
// Extra-time development mode only. Arc/CDF networks not used by this solver.
#define main archived_joint
#include "../../old/AstraJoint.cpp"
#undef main
using namespace routing;
using I=__int128_t;
namespace packet{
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

// Lag multiplier mu >= 1, lower intervals [x,y), require one separator
I dp[Max][K+1],intbest[Max][Max],pref[Max],suff[Max+1];
constexpr I neg=-(I(1)<<110);
int mu=1,tests=0,M=0,lim;
I pen,slack,scale;
vector<pair<int,int>> stackPath;
struct Move{
 int x,y,g,r;
 L c; I d;
 vector<short> shortPath;
};
vector<Move> candidates[Max];
vector<Move*>chain;
I witnessBest=0;
long long enumerated=0, nChain=0;
bool stop(){
    if(interrupted)return true;
    if(sec()>cutoff||M>50000)interrupted=true;
    return interrupted;
}
void collect(int a,int l,I d){
 Seq s;s.reserve(n);
 auto put=[&](int i,int j){s.insert(s.end(),path.begin()+i,path.begin()+j);};
 put(0,a);int k=a+l;
 for(auto it=stackPath.rbegin();it!=stackPath.rend();++it){
   int start=it->first,len=it->second;put(start,start+len);put(k,start);k=start+len;
 }
 put(a,a+l);put(k,n);
 if(rev)reverse(s.begin(),s.end());
 auto Y=eval(s);if(Y.bill==INF)abort();
 int x=rev?n-k:a,y=rev?n-a:k;
 Move m{x,y,Y.arcs.gain-seed.arcs.gain,Y.arcs.risk-seed.arcs.risk,Y.bill-seed.bill,d,{}};
 if(I(capB)*(500000LL*m.g-H*m.r)-pen*m.c!=d)abort();
 m.shortPath.assign(s.begin()+x,s.begin()+y);
 candidates[x].push_back(move(m));++M;
}
void trace(int a,int l,int j,int b,I terminal,I side) {
    if(dp[j][b]+terminal+side<=0||stop())return;
    ++enumerated;
    if(j==a){
        collect(a,l,dp[a][l]+terminal);
        return;
    }
    stackPath.emplace_back(j,b);
    int e=j+b;
    for(int p=a+l;p<j;p++){
       if(sl[j][e]<l+j-p||boundL[j][e]>=p||l-b>sl[p][j]||b-l>sr[p][j])continue;
       I v=terminal+scale*(linkW[e][p]-linkW[p][p]-linkW[j][j])-pen*flipcost(p,j,e);
       for(int h=1;h<=min(lim,p-a);h++){
          int i=p-h;
          if(dp[i][h]==neg)continue;
          I w=v+scale*linkW[i][j];
          if(dp[i][h]+w+side>0)trace(a,l,i,h,w,side);
          if(interrupted)break;
       }
       if(interrupted)break;
    }
    stackPath.pop_back();
}
void solve(bool save){
 using V=I;
 for(int l=1;l<=lim;l++)for(int a=0;a+l<n;a++){
    if(stop())return;
    int first=a+l,last=min({n,first+sr[a][first],boundR[a][first]});
    if(last<first+2)continue;
    for(int i=a;i<=last;i++)fill_n(dp[i],lim+1,neg);
    dp[a][l]=-V(linkW[a][a])*scale;
    for(int i=a;i<last;i++)for(int h=1;h<=min(lim,last-i);h++){
       V d=dp[i][h];if(d==neg)continue;
       ++states;int p=i+h;
       if(i!=a){
         I terminal=scale*(linkW[i][a]+linkW[first][p]-linkW[p][p])-pen*flipcost(a,first,p);
         I delta=d+terminal;
         int x=rev?n-p:a,y=rev?n-a:p;
         if(!save)intbest[x][y]=max(intbest[x][y],delta);
         else{
            I side=(x?pref[x-1]:0)+suff[y+1]+slack;
            if(delta+side>0)trace(a,l,i,h,terminal,side);
            if(interrupted)return;
         }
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
            V nd=add+scale*linkW[e][p]-pen*flipcost(p,j,e);
            dp[j][b]=max(dp[j][b],nd);
         }
       }
    }
 }
}
struct Bound{I value;int price;array<I,Max+1> pre,suf;};
vector<Bound> table;
int selectPrice(int price){
  ++tests;mu=price;
  pen=500000*I(H)*mu;
  for(auto&r:intbest)fill_n(r,n+1,I(0));
  for(bool b:{false,true}){
    rev=b;prepare();solve(false);if(interrupted)return -1;
  }
  Bound slot{};slot.price=price;
  for(int i=0;i<n;i++){
    slot.pre[i+1]=max(slot.pre[i+1],slot.pre[i]);
    for(int j=i+1;j<=n;j++)slot.pre[j]=max(slot.pre[j],(i?slot.pre[i-1]:0)+intbest[i][j]);
  }
  for(int i=n-1;i>=0;i--){
    slot.suf[i]=slot.suf[i+1];
    for(int j=i+1;j<=n;j++)slot.suf[i]=max(slot.suf[i],slot.suf[j+1]+intbest[i][j]);
  }
  if(slot.pre[n]!=slot.suf[0])abort();
  slot.value=slot.pre[n]+I(500000)*H*(mu-1)*(capB-seed.bill);
  table.push_back(slot);
  return int(table.size())-1;
}
void combine(int start,int g,int r,L c){
    if(((++nChain)&1023)==0&&stop())return;
    I raw=scale*(500000LL*g-H*r)-I(500000)*H*c;
    if(c+seed.bill<=capB&&raw>0){
       witnessBest=max(witnessBest,raw);
       ++checks;
       long double z=log1pl((long double)g/H)-(long double)r/500000-(long double)c/capB;
       if(z>bestReal+1e-17){
           bestReal=z;result=witness;bestK=chain.size();
           for(auto e:chain)copy(e->shortPath.begin(),e->shortPath.end(),result.begin()+e->x);
           auto s=eval(result);
           if(s.bill!=seed.bill+c||s.arcs.gain!=seed.arcs.gain+g||s.arcs.risk!=seed.arcs.risk+r)abort();
       }
    }
    for(int i=start;i<n;i++){
       for(auto&b:table)if(raw+I(500000)*H*(b.price-1)*(capB-seed.bill-c)+b.suf[i]<=0)return;
       for(auto&m:candidates[i]){
         chain.push_back(&m);
         combine(m.y+1,g+m.g,r+m.r,c+m.c);
         chain.pop_back();
         if(interrupted)return;
       }
    }
}
string showI(I v){if(v<0)return '-'+showI(-v);return (v>=10?showI(v/10):string())+char('0'+v%10);}
}
int main(int ac,char**av){
 using namespace packet;
 if(ac<2)return 1;
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 cutoff=ac>2?atof(av[2]):3.75;lim=ac>3?clamp(atoi(av[3]),1,K):6;
 ifstream f(av[1]);witness.resize(n);for(int&i:witness){if(!(f>>i))return 3;--i;}
 seed=eval(witness);if(seed.bill>capB||Q+seed.arcs.gain==0)return 4;
 result=witness;
 H=Q+seed.arcs.gain;scale=capB;
 int best=-1;
 for(int price=1;price<=128;price*=2){
   int k=selectPrice(price);if(k<0)break;
   if(best<0||table[k].value<table[best].value)best=k;else break;
   if(table[best].value==0||table[best].pre[n]==0)break;
 }
 if(best<0)return 5;
 auto&entry=table[best];mu=entry.price;pen=I(500000)*H*mu;
 slack=I(500000)*H*(mu-1)*(capB-seed.bill);
 copy_n(entry.pre.begin(),n+1,pref);
 copy_n(entry.suf.begin(),n+2,suff);
 if(entry.value>0&&!interrupted){
   for(bool b:{false,true}){
     rev=b;prepare();solve(true);if(interrupted)break;
   }
   if(!interrupted)combine(0,0,0,0);
 }
 for(int i=0;i<n;i++)cout<<result[i]+1<<(i==n-1?'\n':' ');
 cerr<<"{\"improvement\":"<<(double)bestReal<<",\"best_tangent\":"<<showI(witnessBest)<<",\"mu\":"<<mu<<",\"dual\":"<<showI(entry.value)<<",\"moves\":"<<packet::M<<",\"visited\":"<<enumerated<<",\"chains\":"<<nChain<<",\"picked\":"<<bestK<<",\"iterations\":"<<trans<<",\"states\":"<<states<<",\"accepted_checks\":"<<checks<<",\"complete\":"<<(!interrupted)<<",\"sec\":"<<sec()<<"}\n";
}
