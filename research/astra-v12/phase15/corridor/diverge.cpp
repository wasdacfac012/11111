// Multi-source search for coherent deviations. Triple factors are chosen
// by exact disjoint root savings. This stage requires a legal parent.
#define TRI_NO_MAIN
#include "tri.cpp"
#undef main
namespace deviation {
using namespace triangular;
constexpr int kc=16,limitNode=410000;
using Pos=array<unsigned char,kc>;
struct Cost {L gap,slack;};
struct FS {L start,forced[3];};
struct LinkC{int id,offset;};
struct Group {
 int a,b,c,da,db,m;vector<Cost>D;
 int idx(const Pos&t)const{return ((t[a]*da+t[b]*db+(c<0?0:t[c]))*m);}
};
vector<Group> factors;vector<LinkC> incidence[kc];size_t tableCells=0;
long long edgesT=0,settled=0,legal=0,distinct=0,endings=0,dup=0;
int zlen[kc],C[kc][Max],greatest=0;
bool addGroup(int a,int b,int c,L want){
 int ix=factors.size(),m=c<0?2:3;
 int A=zlen[a],B=zlen[b],Z=c<0?0:zlen[c],db=Z+1,da=(B+1)*db;
 int count=(A+1)*da;
 int outside=n-A-B-Z;
 if(tableCells+count*m>4900000||count>1100000)return false;
 tableCells+=count*m;
 factors.push_back({a,b,c,da,db,m,{}});
 Group& g=factors.back();
 g.D.resize(count*m);
 int sides[3]={a,b,c},jump[3]={da,db,1};
 for(int s=0;s<m;s++)incidence[sides[s]].push_back({ix,s});
 vector<FS> table(count);table[count-1].start=0;
 table[count-1].forced[0]=table[count-1].forced[1]=table[count-1].forced[2]=-inf;
 for(int i=A;i>=0;i--)for(int j=B;j>=0;j--)for(int h=Z;h>=0;h--){
   int id=i*da+j*db+h;if(id==count-1)continue;
   int place[3]={i,j,h},t=i+j+h;auto&cell=table[id];cell.start=-inf;L fees[3]={};
   for(int s=0;s<m;s++){
      int r=sides[s];cell.forced[s]=-inf;if(place[s]>=zlen[r])continue;
      int x=C[r][place[s]],next=id+jump[s];auto&v=table[next];
      if(t>Hi[x]||t+outside<Lo[x]||v.start<=-inf/2)continue;
      bool valid=true;L f=v.start;
      for(int u=0;u<m;u++)if(u!=s){
         int w=sides[u];if(place[u]<req[x][w]){valid=false;break;}
         fees[s]+=cost[x][ib[w]+place[u]];
         if(place[u]<zlen[w])f=max(f,v.forced[u]+profit[x][C[w][place[u]]]);
      }
      if(valid)cell.start=max(cell.start,cell.forced[s]=f-fees[s]);
   }
   for(int s=0;s<m;s++){
      auto&e=g.D[id*m+s];
      if(cell.forced[s]<=-inf/2){e.gap=e.slack=inf;continue;}
      e.gap=cell.start+fees[s]-table[id+jump[s]].start;
      e.slack=cell.start-cell.forced[s];
      if(e.gap<e.slack||e.slack<0)throw logic_error("negative gap");
   }
 }
 if(table.front().start!=want)throw logic_error("suffix mismatch");
 return true;
}
L rootValue,terminalCredit;
bool build(Packing pack){
 for(int a=0;a<k;a++){
   zlen[a]=cover.chains[a].size();if(zlen[a]>=255)return false;
   copy(cover.chains[a].begin(),cover.chains[a].end(),C[a]);
 }
 bool used[kc][kc]={};vector<Fac> order;
 for(int i=0;i<int(bonuses.size());i++)if(pack.weights[i]){
   auto f=bonuses[i];used[f.a][f.b]=used[f.a][f.c]=used[f.b][f.c]=true;order.push_back(f);
 }
 sort(order.begin(),order.end(),[](Fac x,Fac y){
   auto volume=[](Fac x){return (zlen[x.a]+1)*(zlen[x.b]+1)*(zlen[x.c]+1);};
   return volume(x)>volume(y);
 });
 for(auto f:order)if(!addGroup(f.a,f.b,f.c,pairVal[f.a][f.b]+pairVal[f.a][f.c]+pairVal[f.b][f.c]-f.correction))return false;
 for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)if(!used[a][b]&&!addGroup(a,b,-1,pairVal[a][b]))return false;
 terminalCredit=-inf;for(int x=0;x<n;x++)if(Hi[x]==n-1)terminalCredit=max(terminalCredit,-p[x]);
 rootValue=bestPair-pack.value;return true;
}
struct State{
 Pos progress;
 L loss,bill,tokens;
 int t,last,parent,gain,risk;
};
struct Cmp{L priority;int id;
 bool operator<(const Cmp&b)const{return priority==b.priority?id<b.id:priority<b.priority;}
};
static const int tableMask=(1<<20)-1;
int dist[1<<20];
vector<State> statesQ;
Seq original,champ;long double champS;
long double score(Sol v){
 if(v.bill>capB)return -1;
 return 100.L*(Q+v.arcs.gain)/(Q+100000LL*(n-1))*expl(-1.L*v.bill/capB-1.L*v.arcs.risk/500000);
}
int indexKey(const State&s){
 uint64_t x,y;memcpy(&x,s.progress.data(),8);memcpy(&y,s.progress.data()+8,8);
 uint64_t h=(x*0x9e3779b97f4a7c15ULL+y*0x43b0d7e5ULL+s.last)*0x47d193b47e5e2e19ULL;
 int slot=(h>>44)&tableMask;
 while(dist[slot]){
   auto&old=statesQ[dist[slot]-1];
   if(old.last==s.last&&old.progress==s.progress)return slot;
   slot=(slot+1)&tableMask;
 }
 return slot;
}
L rootCredit;
int extend(const State&s,State*z){
 int due=n;for(int a=0;a<k;a++)if(s.progress[a]<zlen[a])due=min(due,Hi[C[a][s.progress[a]]]);
 int count=0;
 for(int a=0;a<k;a++){
    if(s.progress[a]>=zlen[a])continue;
    int x=C[a][s.progress[a]];
    if(s.t<Lo[x]||s.t>Hi[x]||(due<=s.t&&Hi[x]!=due)||(s.t&&w[s.last][x]==-inf))continue;
    bool ok=true;for(int b=0;b<k;b++)if(a!=b&&s.progress[b]<req[x][b]){ok=false;break;}
    if(!ok)continue;
    L loss=s.loss;
    for(auto el:incidence[a]){
       auto &f=factors[el.id];int i=f.idx(s.progress)+el.offset;
       auto &t=f.D[i];if(t.gap>=inf){ok=false;break;}
       loss+=t.gap;
    }
    if(!ok)continue;
    if(s.progress[a]+1<zlen[a])loss+=reduced(x,C[a][s.progress[a]+1]);
    if(!s.t)loss+=rootCredit+q[x];
    else loss-=w[s.last][x]-p[s.last]-q[x];
    if(s.t==n-1)loss+=terminalCredit+p[x];
    auto&v=z[count++];v=s;v.loss=loss;v.t++;v.last=x;v.progress[a]++;
    v.gain+=arc[s.last][x].gain;v.risk+=arc[s.last][x].risk;
    v.bill+=s.tokens*job[x].fee;v.tokens+=job[x].tok;
    edgesT++;
 }
 return count;
}
void completion(const State&s,int code){
 L bill=s.bill,load=s.tokens;int g=s.gain,r=s.risk,y=s.last,i=s.t;
 for(int x:original){
   if(cover.offset[x]<s.progress[cover.lane[x]])continue;
   if(i<Lo[x]||i>Hi[x])return;
   ++i;g+=arc[y][x].gain;r+=arc[y][x].risk;y=x;bill+=load*job[x].fee;load+=job[x].tok;
 }
 if(i!=n||bill>capB)return;
 legal++;
 if(s.t==n){
   ++endings;
   L lower=downward(Z(T)*g,H)-T/500000*r-upward(Z(T)*bill,capB);
   if(lower>rootValue-s.loss)throw logic_error("bad terminal");
 }
 long double value=score({bill,{g,r}});
 if(value<champS+1e-12)return;
 Seq found(s.t);
 for(int j=s.t-1;j>=0;j--){found[j]=statesQ[code].last;code=statesQ[code].parent;}
 for(int x:original)if(cover.offset[x]>=s.progress[cover.lane[x]])found.push_back(x);
 auto v=eval(found);if(v.bill!=bill||v.arcs.gain!=g||v.arcs.risk!=r)throw logic_error("completion");
 champ=move(found);champS=value;
}
#ifdef LAZY_PROJECT
#include "lazy.inc"
#else
bool search(double limit,int mode){
 priority_queue<Cmp>heap;statesQ.reserve(limitNode+1000);
 State root{};root.bill=fixedBill;root.last=n;root.parent=-1;
 statesQ.push_back(root);rootCredit=-inf;
 for(int x=0;x<n;x++)if(!Lo[x])rootCredit=max(rootCredit,-q[x]);
 L base[Max]={};
 State opts[kc];
 for(int t=0;t<n;t++){
    const auto&s=statesQ.back();int count=extend(s,opts),choice=-1;
    for(int i=0;i<count;i++)if(opts[i].last==original[t])choice=i;
    if(choice<0)throw logic_error("parent missing");
    int id=statesQ.size();base[id]=opts[choice].loss;opts[choice].parent=id-1;statesQ.push_back(opts[choice]);dist[indexKey(statesQ.back())]=id+1;
 }
 completion(statesQ.back(),n);
 for(int t=0;t<n;t++)heap.push({0,t});
 while(!heap.empty()&&statesQ.size()<limitNode){
    auto item=heap.top();heap.pop();int id=item.id;const State&s=statesQ[id];
    if((++settled&511)==0&&sec()>limit)break;
    if(id>n&&dist[indexKey(s)]!=id+1)continue;
    if(id>n)completion(s,id);
    if(s.t==n)continue;
    int count=extend(s,opts);L best=inf;
    for(int i=0;i<count;i++)best=min(best,opts[i].loss);
    for(int i=0;i<count;i++){
       State &v=opts[i];int slot=indexKey(v);
       if(dist[slot]&&statesQ[dist[slot]-1].loss<=v.loss){dup++;continue;}
       v.parent=id;L priority=base[v.t]-v.loss;
       if(mode==1)priority=item.priority-(v.loss-best);
       else if(mode==2)priority=base[v.t]-v.loss-(v.loss-best);
       int code=statesQ.size();statesQ.push_back(v);dist[slot]=code+1;heap.push({priority,code});distinct++;
    }
    greatest=max(greatest,int(heap.size()));
 }
 return true;
}
#endif
int diverge(int argc,char**argv){
 if(argc<4)return 2;
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 ifstream src(argv[3]);int u;while(src>>u)original.push_back(u-1);Sol base=eval(original);if(base.bill>capB)return 2;
 champ=original;champS=score(base);double limit=atof(argv[1]);int steps=argc>4?atoi(argv[4]):100,mode=argc>5?atoi(argv[5]):0;
 init(base);bool ok=false;double searched=0;
 if(k<=kc&&H>=10000){
   train(max(1,steps),limit*.28);enumerate(limit*.55);auto g=packGreedy();
   buffer.clear();buffer.shrink_to_fit();
   if(build(g)&&sec()<limit-.01){searched=sec();ok=search(limit-.01,mode);}
 }
 Sol answer=eval(champ);if(answer.bill>capB)return 4;
 cerr<<setprecision(15)<<"{\"before\":"<<score(base)<<",\"after\":"<<champS<<",\"wins\":"<<int(champ!=original)<<",\"calls\":"<<int(ok)<<",\"wall\":"<<sec()<<",\"k\":"<<k<<",\"passes\":"<<passes<<",\"triangles\":"<<feasible<<",\"tables\":"<<tableCells<<",\"searchStart\":"<<searched<<",\"generated\":"<<edgesT<<",\"events\":"<<settled<<",\"distinct\":"<<distinct<<",\"duplicates\":"<<dup<<",\"maxHeap\":"<<greatest<<",\"terminals\":"<<endings<<",\"stable\":"<<legal<<",\"rootUB\":"<<(ok?exact::show(exact::ub(H,rootValue)):"0")<<"}\n";
 for(int i=0;i<n;i++)cout<<champ[i]+1<<(i+1==n?'\n':' ');return 0;
}
}
#ifndef DIVERGE_NO_MAIN
int main(int argc,char**argv){return deviation::diverge(argc,argv);}
#endif
