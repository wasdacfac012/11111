// Exact tangent Bellman over monotone directed bridges between parent ideals.
#define main old_arc_entry
#include "../../../old/AstraJoint.cpp"
#undef main
#include "../../../phase12/chain_pair_budget.hpp"
#include <sys/resource.h>
namespace bridges{
using namespace routing;
using Good=__int128_t;
constexpr Good Nil=-(Good(1)<<120);
constexpr int MaxDim=15;
string str(Good x){bool neg=x<0;if(neg)x=-x;string s;do{s=char('0'+x%10)+s;x/=10;}while(x);return neg?"-"+s:s;}
chainpair::Model Mdl;
int k,H,cap=2048;
Good w[Max][Max],rate[Max];
long double evalScore(Sol e){
 return 100.L*(Q+e.arcs.gain)/(Q+100000LL*(n-1))*expl(-(long double)e.bill/capB-(long double)e.arcs.risk/500000);
}
struct Proposal{Good val=Nil;int prev=-1;int last=-1;Seq seq;};
struct Anchor{
 vector<int> q;vector<Proposal> labels;
 L O=0;int key=-1;
 int locate(int j){
    for(int s=0;s<(int)labels.size();++s)if(labels[s].last==j)return s;
    labels.emplace_back();labels.back().last=j;return (int)labels.size()-1;
 }
};
struct Route{Seq order;int pos[Max],idx[Max];};
vector<Anchor> nodes;
vector<Route> parents;
struct Cell{
 Good z[MaxDim];unsigned short prev[MaxDim];unsigned mask=0;
};
vector<Cell> dp;
double deadline;
long long expanded=0,reachable=0,evals=0,boxes=0,tooWide=0,span=0,crossed=0;
bool complete=true;
ofstream geom;
void load(Seq p){
 Route parent;parent.order=p;
 vector<int> q(k);L O=0;
 for(int t=0;t<=n;t++){
   int id=-1;
   for(auto&r:parents)if(nodes[r.idx[t]].q==q){id=r.idx[t];break;}
   if(id<0){id=nodes.size();nodes.emplace_back();auto&z=nodes.back();z.q=q;z.O=O;z.key=id;}
   parent.idx[t]=id;
   if(t<n){int i=p[t];parent.pos[i]=t;q[Mdl.lane[i]]++;O+=job[i].tok;}
 }
 parents.push_back(parent);
}
void propagate(Anchor&u,Anchor&v,int j){
 int id=v.locate(j);auto&r=v.labels[id];
 for(int h=0;h<(int)u.labels.size();h++){
   auto&l=u.labels[h];Good z=l.val+w[l.last][j]-rate[j]*u.O;
   if(z>r.val)r={z,u.key*Max+h,j,Seq{j}};
 }
}
void bridge(Anchor&u,int i,Route&dest,int j){
 if(j<=i||j>n)return;
 int dims=0;int lane[MaxDim],rad[MaxDim],stride[MaxDim],ix[Max];
 fill_n(ix,k,-1);
 unsigned long long vol=1;
 auto&lo=nodes[dest.idx[j]];
 for(int a=0;a<k;a++){
   int d=lo.q[a]-u.q[a];if(d<0)throw logic_error("containment");if(!d)continue;
   vol*=d+1;if(vol>(unsigned)cap||dims==MaxDim){tooWide++;return;}
   ix[a]=dims;lane[dims]=a;rad[dims++]=d+1;
 }
 int end=j;
 while(end<n){
    int a=Mdl.lane[dest.order[end]],r=ix[a];int size=r<0?1:rad[r];
    auto v=vol/size*(size+1);
    if(v>(unsigned)cap||(r<0&&dims==MaxDim))break;
    vol=v;if(r<0){ix[a]=r=dims++;lane[r]=a;rad[r]=1;}
    rad[r]++;end++;
 }
 if(vol<=2)return;
 if(geom)geom<<u.key<<" "<<i<<" "<<j<<" "<<end<<" "<<dest.idx[end]<<" "<<vol<<" "<<(&dest-parents.data())<<"\n";
 boxes++;expanded+=vol;span=max<long long>(span,end-i);
 int mult=1,tgt=0;
 for(int a=0;a<dims;a++){
   stride[a]=mult;mult*=rad[a];int c=lane[a];
   tgt+=stride[a]*(lo.q[c]-u.q[c]);
 }
 // Dependence on inactive coordinates is fixed by the legal endpoint.
 int needs[Max][MaxDim];int item[MaxDim][Max];
 for(int b=0;b<dims;b++){
   auto&C=Mdl.chains[lane[b]];int from=u.q[lane[b]];
   for(int r=1;r<rad[b];r++){
     int x=item[b][r]=C[from+r-1];
     for(int a=0;a<dims;a++){
       int need=0,c=lane[a];
       for(int z=1;z<rad[a];z++)if(preds[x][Mdl.chains[c][u.q[c]+z-1]])need=z;
       needs[x][a]=need;
     }
   }
 }
 int prog[MaxDim]{},last[MaxDim]{};L tok=u.O;int rank=i;unsigned live=0;
 for(int idx=1;idx<mult;idx++){
   for(int b=0;b<dims;b++){
     ++prog[b];
     if(prog[b]<rad[b]){
       ++rank;last[b]=item[b][prog[b]];tok+=job[last[b]].tok;live|=1u<<b;break;
     }
     for(int r=1;r<rad[b];r++)tok-=job[item[b][r]].tok;
     rank-=rad[b]-1;prog[b]=0;live&=~(1u<<b);
   }
   auto&v=dp[idx];v.mask=0;
   for(unsigned s=live;s;s&=s-1){
     int b=__builtin_ctz(s),task=last[b],prev=idx-stride[b];
     if(rank-1<Lo[task]||rank-1>Hi[task])continue;
     if(prev&&!dp[prev].mask)continue;
     bool ok=true;for(int a=0;a<dims;a++)if(needs[task][a]>prog[a]){ok=false;break;}
     if(!ok)continue;
     Good z=Nil;int arg=-1;evals++;
     if(!prev){
       for(int h=0;h<(int)u.labels.size();h++){
          auto&l=u.labels[h];Good f=l.val+w[l.last][task];if(f>z)z=f,arg=h;
       }
     }else{
       auto&p=dp[prev];for(unsigned x=p.mask;x;x&=x-1){
          int h=__builtin_ctz(x),other=h==b?item[h][prog[h]-1]:last[h];
          Good f=p.z[h]+w[other][task];if(f>z)z=f,arg=h;
       }
     }
     if(arg<0)continue;
     v.z[b]=z-rate[task]*(tok-job[task].tok);v.prev[b]=arg;v.mask|=1u<<b;
   }
   reachable+=v.mask!=0;
   if(idx==tgt){
     if(rank!=j)throw logic_error("rank");
     auto&target=nodes[dest.idx[j]];
     for(unsigned s=v.mask;s;s&=s-1){
       int b=__builtin_ctz(s),task=last[b],id=target.locate(task);auto&r=target.labels[id];
       if(v.z[b]<=r.val)continue;
       int h=b,step=idx;
       Seq path(j-i);int t=j-i;
       while(step){
         int a=h;h=dp[step].prev[a];
         path[--t]=item[a][step/stride[a]%rad[a]];step-=stride[a];
       }
       if(t)throw logic_error("backtrack");
       r={v.z[b],u.key*Max+h,task,move(path)};
     }
     if(j<end)tgt+=stride[ix[Mdl.lane[dest.order[j++]]]];
   }
 }
}
int run(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish()||argc<5)return 2;
 deadline=stod(argv[1]);cap=stoi(argv[2]);if(cap<2||cap>32768)return 2;
 Mdl.build();k=Mdl.chains.size();if(k>64)return 3;
 Seq best;long double ref=-1e60,bestScore=ref;
 for(int l=3;l<argc;l++){
   ifstream f(argv[l]);Seq p(n);for(int&i:p){if(!(f>>i)||i<1||i>n)return 2;--i;}
   Sol e=eval(p);if(e.bill>capB)return 2;
   if(evalScore(e)>bestScore)best=p,bestScore=evalScore(e);
   load(p);
 }
 if(getenv("GEOM"))geom.open(getenv("GEOM"));
 ref=bestScore;H=Q+eval(best).arcs.gain;if(H<10000)return 3;
 for(int i=0;i<n;i++){
   rate[i]=Good(H)*500000*job[i].fee;
   for(int j=0;j<n;j++)w[i][j]=Good(capB)*(Good(500000)*arc[i][j].gain-Good(H)*arc[i][j].risk);
 }
 Good goal=0;L op=0;int pi=n;
 for(int i:best){goal+=w[pi][i]-op*rate[i];op+=job[i].tok;pi=i;}
 dp.resize(cap);nodes[0].labels.push_back({0,-1,n,{}});
 int m=parents.size();
 vector<vector<int>> stop(m,vector<int>(m));
 for(int t=0;t<n;t++){
   for(int s=0;s<m;s++){
     auto&source=parents[s];auto&u=nodes[source.idx[t]];
     propagate(u,nodes[source.idx[t+1]],source.order[t]);
     for(int b=0;b<m;b++)if(b!=s){
       auto&dest=parents[b];int&j=stop[s][b];
       if(complete&&sec()>deadline)complete=false;
       if(complete)bridge(u,t,dest,max(t+1,j));
       j=max(j,1+dest.pos[source.order[t]]);
     }
   }
 }
 int idx=parents.front().idx[n];Good top=Nil;int over=0;
 for(int h=0;h<(int)nodes[idx].labels.size();h++){
   int start=idx,s=h;Seq path;auto opt=nodes[idx].labels[h].val;
   top=max(top,opt);
   while(start){
     auto &r=nodes[start].labels[s];path.insert(path.end(),r.seq.rbegin(),r.seq.rend());
     crossed+=r.seq.size()>1;start=r.prev/Max;s=r.prev%Max;
   }
   reverse(path.begin(),path.end());auto e=eval(path);if(e.bill==INF)throw logic_error("invalid");
   Good score=0;L tk=0;int last=n;
   for(int i:path){score+=w[last][i]-tk*rate[i];tk+=job[i].tok;last=i;}
   if(score!=opt)throw logic_error("telescope");
   if(e.bill>capB){over++;continue;}
   if(evalScore(e)>bestScore)best=path,bestScore=evalScore(e);
 }
 if(top<goal)throw logic_error("dropped parent");
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(15)<<"{\"n\":"<<n<<",\"k\":"<<k<<",\"m\":"<<m<<",\"score\":"<<bestScore<<",\"ref\":"<<ref<<",\"gain\":"<<bestScore-ref<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<",\"complete\":"<<complete<<",\"over\":"<<over<<",\"boxes\":"<<boxes<<",\"skipped\":"<<tooWide<<",\"span\":"<<span<<",\"expanded\":"<<expanded<<",\"reachable\":"<<reachable<<",\"labels\":"<<evals<<",\"walked\":"<<crossed<<",\"reference\":"<<str(goal)<<",\"maximum\":"<<str(top)<<"}\n";
 for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');return 0;
}
}
int main(int argc,char**argv){return bridges::run(argc,argv);}
