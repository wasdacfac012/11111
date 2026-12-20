// Exact integral support functions, rational logarithm lower certificates.
auto &rg=resourceGraph;
using ZZ=__int128_t;
struct Plane {L h; vector<ZZ> u; ZZ cutoff;};
vector<Plane> bank;
uint64_t calls=0,cut=0,leaf=0,floors=0,passes=0;
Seq path;
ZZ floorRatio(ZZ x,ZZ d){return x/d-(x%d<0);}
ZZ threshold(L H){
 const ZZ x=Q+bestSol.arcs.gain;
 const ZZ s=x+H,delta=x-H;
 if(x==0)return -(ZZ(1)<<124);
 const ZZ num=delta>=0?2*delta:2*delta*s,den=delta>=0?s:s*s-delta*delta;
 const ZZ u=ZZ(H)*500000*capB;
 return (ZZ(H-Q)*500000*capB-ZZ(H)*capB*bestSol.arcs.risk-ZZ(500000)*H*(bestSol.bill-fixedBill))
      + (u/den)*num+floorRatio((u%den)*num,den);
}
ZZ edgeW(L H,L g,L r,L c){
 return (ZZ(500000)*g-ZZ(H)*r)*capB - ZZ(500000)*H*c;
}
void refresh(){for(auto &p:bank)p.cutoff=threshold(p.h);}
L price(L H){
 Plane plane{H,vector<ZZ>(rg.totalStates),0};vector<signed char> pick(rg.totalStates,-1);
 for(int h=(int)rg.size()-1;h>=0;--h){
    if(!(h&255)&&sec()>stopAt)return -1;
    auto &w=rg.v[h];if(h==rg.fullNode)continue;
    for(unsigned m=w.lastMask;m;m&=m-1){
      int l=__builtin_ctz(m),at=rg.state(h,l),i=rg.previous(h,l);
      ZZ z=-(ZZ(1)<<124);
      for(int a=0;a<k;++a)if(w.child[a]>=0){
        int j=ch[a][w.q[a]];
        auto e=arc[i][j];ZZ v=edgeW(H,e.gain,e.risk,w.output*job[j].fee)+plane.u[rg.state(w.child[a],a)];
        if(v>z){z=v;pick[at]=a;}
      }
      if(pick[at]<0)throw logic_error("unreachable terminal");
      plane.u[at]=z;
    }
 }
 Seq p;
 for(int h=0,l=k;h!=rg.fullNode;){
   int a=pick[rg.state(h,l)];p.push_back(ch[a][rg.v[h].q[a]]);h=rg.v[h].child[a];l=a;
 }
 auto v=eval(p);if(v.bill>=INF||edgeW(H,v.arcs.gain,v.arcs.risk,v.bill-fixedBill)!=plane.u[0])throw logic_error("bad trace");
 offer(p);++passes;bank.push_back(move(plane));refresh();
 sort(bank.begin(),bank.end(),[](auto&a,auto&b){return (long double)(a.u[0]-a.cutoff)/a.h<(long double)(b.u[0]-b.cutoff)/b.h;});
 size_t limit=min<size_t>(12,(76ULL<<20)/(sizeof(ZZ)*rg.totalStates));
 if(bank.size()>limit)bank.pop_back();
 return Q+v.arcs.gain;
}
bool visit(int h,int l,L g,L r,L c){
 if(!(++calls&16383)&&sec()>stopAt)return false;
 auto &w=rg.v[h];if(c+w.cmin+fixedBill>capB){++floors;return true;}
 int at=rg.state(h,l);
 for(auto &p:bank)if(edgeW(p.h,g,r,c)+p.u[at]<=p.cutoff){++cut;return true;}
 if(h==rg.fullNode){++leaf;ZZ old=bestLo;offer(path);if(old!=bestLo)refresh();return true;}
 int i=rg.previous(h,l);
 pair<ZZ,int> tries[KMAX];int m=0;
 auto &p=bank[0];
 for(int a=0;a<k;++a)if(w.child[a]>=0){
   int j=ch[a][w.q[a]];auto e=arc[i][j];ZZ v=edgeW(p.h,e.gain,e.risk,w.output*job[j].fee)+p.u[rg.state(w.child[a],a)];
   tries[m++]={-v,a};
 }
 sort(tries,tries+m);
 for(int f=0;f<m;f++){
   int a=tries[f].second,j=ch[a][w.q[a]];auto e=arc[i][j];path.push_back(j);
   if(!visit(w.child[a],a,g+e.gain,r+e.risk,c+w.output*job[j].fee))return false;
   path.pop_back();
 }
 return true;
}
int runPrice(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(n==1&&Q==0)Q=1;
 if(argc>1)stopAt=atof(argv[1]);
 if(argc>2){ifstream f(argv[2]);Seq w(n);for(int &i:w){if(!(f>>i)||i<1||i>n)return 2;--i;}offer(w);if(!have)return 2;}
 warm();cover();bool complete=false;
 if(!unsupported&&rg.build(stopAt)&&rg.feasible){
    L lo=1,hi=Q+100000LL*(n-1),h=max(1,Q+bestSol.arcs.gain);
    while(lo<=hi&&sec()<stopAt){
       L x=price(h);if(x<0)break;
       if(bank[0].u[0]<=bank[0].cutoff||x==h)break;
       if(x>h)lo=h+1;else hi=h-1;
       h=(lo+hi)/2;
    }
    if(!bank.empty())complete=visit(0,k,0,0,0);
 }
 if(have){for(int j:best)cout<<j+1<<" ";cout<<"\n";}
 bool exact=complete&&have&&otherHi<=bestLo;
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(17)<<"{\"exact\":"<<int(exact)<<",\"complete\":"<<int(complete)<<",\"passes\":"<<passes<<",\"n\":"<<n<<",\"k\":"<<k<<",\"score\":"<<pts(bestLo)<<",\"states\":"<<rg.totalStates<<",\"calls\":"<<calls<<",\"floor_cuts\":"<<floors<<",\"price_cuts\":"<<cut<<",\"leaves\":"<<leaf<<",\"rss_kib\":"<<ru.ru_maxrss<<",\"seconds\":"<<sec();
 if(!bank.empty())cerr<<",\"h\":"<<bank[0].h<<",\"x\":"<<Q+bestSol.arcs.gain<<",\"excess\":\""<<show(bank[0].u[0]-bank[0].cutoff)<<"\"";
 cerr<<"}\n";return have?0:3;
}
}
int main(int ac,char**av){return astra_chain::runPrice(ac,av);}
