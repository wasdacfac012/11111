// Nested noncrossing block exchanges. Complete scalar chart on retained atoms.
// Endpoints of every atom are known even before solving its nested interior.
#include "reader.hpp"
namespace nest {
using namespace routing;using W=__int128_t;
constexpr W neg=-(W(1)<<120);
W edge[Max][Max],original[Max];
int pos[Max],minsucc[Max],maxpred[Max];
Load preCost[Max];
Seq p;
Sol base;
int H,passes=0,wins=0,moved=0,span=0,deep=0,countUsed=0;
W firstGain=neg,lastGain=neg;
long long candidates=0,accepted=0,work=0,cells=0;
struct Atom{
 int l,r,m,first,last;
 W fixed,value,key;
};
struct Chart{W val;int par;};
vector<Atom> nodes;Seq beginAt[Max],endAt[Max];
vector<Chart> states;
string asstr(W w){bool sign=w<0;if(sign)w=-w;string s;do{s+=char('0'+w%10);w/=10;}while(w);if(sign)s+='-';reverse(s.begin(),s.end());return s;}
long double score(Sol z){
 if(z.bill>capB)return -1;
 return 100.L*(Q+z.arcs.gain)/(Q+100000LL*(n-1))*expl(-1.L*z.bill/capB-1.L*z.arcs.risk/500000);
}
W scalar(Sol z){return (W(z.arcs.gain)*500000-W(H)*z.arcs.risk)*capB-W(H)*500000*(z.bill-base.bill);}
bool construct(int keep,int maxBlock,double deadline){
 H=max(1,Q+base.arcs.gain);nodes.clear();preCost[0]={};
 for(int i=0;i<n;i++){
    pos[p[i]]=i;beginAt[i].clear();endAt[i].clear();
    preCost[i+1]=preCost[i]+job[p[i]];
    for(int j=0;j<n;j++){auto z=arc[p[i]][p[j]];edge[i][j]=(W(z.gain)*500000-W(H)*z.risk)*capB;}
 }
 original[0]=0;for(int i=1;i<n;i++)original[i]=original[i-1]+edge[i-1][i];
 for(int i=0;i<n;i++){
   maxpred[i]=-1;minsucc[i]=n;
   for(int v:pre[p[i]])maxpred[i]=max(maxpred[i],pos[v]);
   for(int v:post[p[i]])minsucc[i]=min(minsucc[i],pos[v]);
 }
 for(int l=0;l<n;l++){
    if(sec()>deadline)return false;
    nodes.push_back({l,l,0,l,l,0,0,0});
    vector<Atom> proposals;
    for(int r=l+1;r<n;r++)for(int m=1;m<=maxBlock&&l+2*m<=r+1;m++){
       int a=l+m,b=r-m+1,shift=b-l;
       bool ok=true;
       for(int j=0;j<m;j++){
         int x=l+j,y=b+j;
         if(x+shift>Hi[p[x]]||y-shift<Lo[p[y]]||(minsucc[x]>=a&&minsucc[x]<=r)||(maxpred[y]>=l&&maxpred[y]<b)){ok=false;break;}
         // Other direct edges can be hidden by an internal predecessor/successor.
         if(m>1){
           for(int v:post[p[x]])if(a<=pos[v]&&pos[v]<=r){ok=false;break;}
           for(int v:pre[p[y]])if(l<=pos[v]&&pos[v]<b){ok=false;break;}
           if(!ok)break;
         }
       }
       if(!ok)continue;
       Load A=preCost[a]-preCost[l],M=preCost[b]-preCost[a],B=preCost[r+1]-preCost[b];
       I64 dc=flip(A,M)+flip(A,B)+flip(M,B);
       W inner=(original[a-1]-original[l])+(original[r]-original[b])-W(H)*500000*dc;
       W proxy=inner-(original[r]-original[l]);
       proxy+=a==b?edge[r][l]:edge[r][a]+original[b-1]-original[a]+edge[b-1][l];
       if(l>0)proxy+=edge[l-1][b]-edge[l-1][l];
       if(r+1<n)proxy+=edge[a-1][r+1]-edge[r][r+1];
       proposals.push_back({l,r,m,b,a-1,inner,0,proxy});candidates++;
    }
    if(keep>0&&int(proposals.size())>keep){
       nth_element(proposals.begin(),proposals.begin()+keep,proposals.end(),[](auto&x,auto&y){return x.key>y.key;});
       proposals.resize(keep);
    }
    if(nodes.size()+proposals.size()>120000)return false;
    nodes.insert(nodes.end(),proposals.begin(),proposals.end());
 }
 accepted+=nodes.size()-n;
 sort(nodes.begin(),nodes.end(),[](const auto&x,const auto&y){return make_tuple(x.r-x.l,x.l,x.m)<make_tuple(y.r-y.l,y.l,y.m);});
 for(int i=0;i<int(nodes.size());i++){auto&f=nodes[i];beginAt[f.l].push_back(i);endAt[f.r].push_back(i);}
 states.resize(nodes.size());return true;
}
// Fill an interval from left to right. Atom output endpoints are fixed.
W bridge(int l,int r,int before,int after,Seq*ids=nullptr){
 if(l>r)return edge[before][after];
 for(int i=l;i<=r;i++){
    for(int y:beginAt[i]){
       auto&b=nodes[y];if(b.r>r)break;
       W best=neg;int who=-1;
       if(i==l)best=edge[before][b.first];
       else for(int x:endAt[i-1]){
          auto&a=nodes[x];if(a.l<l)break;
          W got=states[x].val+edge[a.last][b.first];work++;
          if(got>best)best=got,who=x;
       }
       states[y]={best+b.value,who};cells++;
    }
 }
 W best=neg;int who=-1;
 for(int x:endAt[r]){
    auto&a=nodes[x];if(a.l<l)break;
    W got=states[x].val+edge[a.last][after];
    if(got>best)best=got,who=x;
 }
 if(ids){for(;who>=0;who=states[who].par)ids->push_back(who);reverse(ids->begin(),ids->end());}
 return best;
}
void expand(const Seq& ids,Seq&ans,int depth){
 for(int x:ids){
   auto&a=nodes[x];if(!a.m){ans.push_back(p[a.l]);continue;}
   countUsed++;deep=max(deep,depth);
   ans.insert(ans.end(),p.begin()+a.first,p.begin()+a.r+1);
   Seq children;W v=bridge(a.last+1,a.first-1,a.r,a.l,&children);
   if(v+a.fixed!=a.value)throw logic_error("bad parse");
   expand(children,ans,depth+1);
   ans.insert(ans.end(),p.begin()+a.l,p.begin()+a.last+1);
 }
}
bool step(int keep,int maxBlock,double deadline){
 if(!construct(keep,maxBlock,deadline))return false;
 for(auto &a:nodes)if(a.m){
    if(sec()>deadline)return false;
    a.value=a.fixed+bridge(a.last+1,a.first-1,a.r,a.l);
 }
 Seq ids,ans;W best=bridge(0,n-1,n,n,&ids);expand(ids,ans,1);
 Sol z=eval(ans);if(z.bill==INF||scalar(z)!=best||best<scalar(base))throw logic_error("coverage");
 lastGain=best-scalar(base);if(!passes)firstGain=lastGain;passes++;
 if(score(z)>score(base)+1e-12){
    for(int i=0;i<n;i++){moved+=ans[i]!=p[i];span=max(span,abs(i-pos[ans[i]]));}
    p=move(ans);base=z;wins++;return true;
 }
 return false;
}
int start(int argc,char**argv){
 if(argc<4)return 2;AstraTextReader input;if(!input.load()||!input.finish())return 2;if(n==1&&Q==0)Q=1;
 ifstream parent(argv[3]);int u;while(parent>>u)p.push_back(u-1);base=eval(p);if(base.bill>capB)return 3;
 double limit=atof(argv[1]);int keep=argc>4?atoi(argv[4]):12,m=argc>5?atoi(argv[5]):8;
 long double before=score(base);
 while(sec()<limit-.025&&step(keep,min(m,n/2),limit-.015)&&argc<7){}
 cerr<<setprecision(15)<<"{\"before\":"<<before<<",\"after\":"<<score(base)<<",\"wins\":"<<wins<<",\"calls\":"<<passes<<",\"wall\":"<<sec()<<",\"candidates\":"<<candidates<<",\"retained\":"<<accepted<<",\"atoms\":"<<countUsed<<",\"nesting\":"<<deep<<",\"moves\":"<<moved<<",\"span\":"<<span<<",\"arcs\":"<<work<<",\"states\":"<<cells<<",\"first_gain\":\""<<asstr(firstGain)<<"\",\"last_gain\":\""<<asstr(lastGain)<<"\"}\n";
 for(int i=0;i<n;i++)cout<<p[i]+1<<(i+1==n?'\n':' ');return 0;
}
}
int main(int argc,char**argv){return nest::start(argc,argv);}
