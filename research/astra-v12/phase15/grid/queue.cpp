#define GRIDLIB
#include "grid.cpp"
namespace grid15{
using Key=array<uint8_t,16>;
struct State{
 Key q;
 L value,lb;
 int prev;
 uint16_t last,avail;
};
static_assert(sizeof(State)==40,"size");
struct Proposal{int id,choice;L bound;bool operator<(const Proposal&b)const{return bound<b.bound;}};
constexpr int cap=2100000,sz=1<<22;
int table[sz];
vector<State> states;vector<priority_queue<Proposal>> heaps;
int bestCount=0,leaves=0,resets=0;
long long evals=0;
Seq answer;long double topScore=-1;
int nxt[16][256];
L arrival[Max][16][256],shift[Max][16][256],cash[Max][16][256];
void arrays(){
 auto price=[](int j){return j<0?0LL:saved[j];};
 for(int k=0;k<K;k++){
   auto&c=C.chains[k];assert(c.size()<256);
   for(int v=0;v<=int(c.size());v++)nxt[k][v]=v<(int)c.size()?c[v]:n;
 }
 for(int i=0;i<n;i++)for(int b=0;b<K;b++)if(C.lane[i]!=b){
    int a=C.lane[i],u=C.offset[i];auto e=preA[i][b];
    for(int v=0;v<=int(C.chains[b].size());v++){
       auto&t=terms[e.x+v];
       if(t.cost==inf){arrival[i][b][v]=-inf;continue;}
       arrival[i][b][v]=-price(t.p);
       shift[i][b][v]=price(t.l)-price(t.r)-t.cost;
       cash[i][b][v]=job[i].tok*C.prices[b][v]+C.cell(a,b,u+1,v)-C.cell(a,b,u,v);
    }
 }
}
int find(const Key&q,int j){
 uint64_t a,b;memcpy(&a,&q,8);memcpy(&b,q.data()+8,8);
 uint64_t h=(a*11400714819323198485ULL)^(b*0xd2b74407b1ce6e93ULL)^(j*0x9e3779b984129aceULL);
 h=(h^(h>>31))*0x94d049bb133111ebULL;int i=(h>>38)&(sz-1);
 while(table[i]&&!(states[table[i]].last==j&&states[table[i]].q==q))i=(i+1)&(sz-1);
 return i;
}
void enqueue(int id,int t,const Match&m){
 auto&s=states[id];L best=-inf;int pick=-1;
 for(unsigned a=s.avail;a;a&=a-1){
   int k=__builtin_ctz(a),j=nxt[k][s.q[k]];
   if(m.w[s.last][j]==-inf){s.avail^=1<<k;continue;}
   L h=s.value+benefit[s.last][j]+m.v[j];
   bool ok=true;
   for(int b=0;b<K;b++){L x=arrival[j][b][s.q[b]];if(x==-inf){ok=false;break;}h+=x;}
   if(!ok){s.avail^=1<<k;continue;}
   if(h>best)best=h,pick=k;
 }
 if(pick>=0)heaps[t].push({id,pick,best});
}
unsigned options(const Key&q,int t){
 int due=-1,mask=0;
 for(int k=0;k<K;k++){
   int j=nxt[k][q[k]];if(j==n)continue;
   if(Hi[j]<t)return 0;
   if(Hi[j]==t){if(due!=-1)return 0;due=k;}
   if(Lo[j]<=t)mask|=1<<k;
 }
 return due<0?mask:(mask&(1<<due));
}
void consider(int id,L bound){
 Seq v(n);for(int k=n-1;k>=0;k--){v[k]=states[id].last;id=states[id].prev;}
 auto z=eval(v);assert(z.bill<=capB);leaves++;
 assert(bound>=downward(Z(T)*z.arcs.gain,H)-T/500000*z.arcs.risk-upward(Z(T)*z.bill,capB));
 long double score=100.L*(Q+z.arcs.gain)/(Q+100000.L*(n-1))*expl(-z.arcs.risk/500000.L-(long double)z.bill/capB);
 if(score>topScore){topScore=score;answer=v;bestCount++;}
}
void scan(Match&m,L root,double limit){
 arrays();states.reserve(cap+1);heaps.resize(n+1);int rounds=0;
 states.push_back({{},root+m.u[n],fixedBill+C.initialRemaining,-1,(uint16_t)n,(uint16_t)options({},0)});
 enqueue(0,0,m);
 while(sec()<limit&&states.size()<cap){
    int quota=1<<min(7,rounds/2);int pops=0;
    for(int t=0;t<n;t++){
       auto&h=heaps[t];int count=0;
       while(!h.empty()&&count<quota&&states.size()<cap){
          auto z=h.top();h.pop();pops++;evals++;
          if((evals&4095)==0&&sec()>limit)return;
          auto&s=states[z.id];
          if(z.id&&table[find(s.q,s.last)]!=z.id)continue;
          int k=z.choice,j=nxt[k][s.q[k]];s.avail^=1<<k;enqueue(z.id,t,m);
          L lb=s.lb,x=s.value+benefit[s.last][j]+m.v[j]+m.u[j];Key q=s.q;
          for(int b=0;b<K;b++)lb+=cash[j][b][q[b]],x+=shift[j][b][q[b]];
          if(lb>capB)continue;
          q[k]++;int index=find(q,j);int prev=table[index];
          if(prev&&states[prev].value>=x)continue;
          if(prev)resets++;
          int id=table[index]=states.size();
          states.push_back({q,x,lb,z.id,(uint16_t)j,(uint16_t)options(q,t+1)});
          if(t+1==n){if(m.w[j][n]!=-inf)consider(id,x+m.v[n]);}
          else enqueue(id,t+1,m);
          count++;
       }
    }
    if(!pops)break;
    rounds++;
 }
}
int primal(int ac,char**av){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 double limit=ac>1?atof(av[1]):3.9;
 H=Q+64000*(n-1);if(H<10000)return 3;
 prepare();if(K>16)return 3;for(auto&a:C.chains)if(a.size()>255)return 3;
 int steps=ac>2?atoi(av[2]):10;fit(steps,limit*.30);
 Match m(n+1);L bound=validate(m,saved);
 double start=sec();scan(m,bound,limit);
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(12)<<"QSTAT "<<n<<" "<<K<<" "<<topScore<<" "<<states.size()<<" "<<evals<<" "<<resets<<" "<<leaves<<" "<<bestCount<<" "<<start<<" "<<sec()<<" "<<ru.ru_maxrss<<endl;
 if(answer.empty())return 5;
 for(int i=0;i<n;i++)cout<<answer[i]+1<<(i+1==n?'\n':' ');return 0;
}
}
int main(int ac,char**av){try{return grid15::primal(ac,av);}catch(const length_error&){return 3;}}
