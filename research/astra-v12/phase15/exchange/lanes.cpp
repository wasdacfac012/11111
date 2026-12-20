#include "eject_base.hpp"
namespace sparse {
using namespace eject;
using V=__int128_t;
using W=uint64_t;
const int Mstates=125000,Mlinks=390000,Mhash=1<<19,Mtrace=33000000;
const V neg=-(V(1)<<110);
struct State { W key; long long sum;int last;};
struct Label { V score;int previous;int trace;int last; };
State layer[2][Mstates];
Label labels[2][Mlinks];
int mark[Mhash],owner[Mhash],cold=0;
int back[Mtrace],tr0[N];
W forbidden[N][N][8],allowByTime[N][8],suffix[N][8];
int top,slot,ns,nl,limitq,currentTime,ends[12],cnt,jj[12],dueCount[N],due[N][N],e0;
V weight[N][N],rate[N];
int low[N],high[N],pretab[N][N],roots[N][N],ncand[N];
bool abortGraph=false;
long long visited,allterms,touched,steps,explored;
double endtime;
string reason;
struct Out{V val;bool ok;int trace;};
inline W insertPoint(int j){
  int h=0;W r=1;
  while(h<cnt&&ends[h]<j)r=(r<<9)|ends[h++];
  if(h<cnt&&ends[h]==j)++h;else r=(r<<9)|j;
  if(h<cnt&&ends[h]==j+1)++h;else r=(r<<9)|(j+1);
  while(h<cnt)r=(r<<9)|ends[h++];
  return r;
}
inline bool has(int j){
   int i=0;while(i<cnt&&ends[i]<=j)++i;
   return !(i&1);
}
inline bool valid(int j){
  for(int i=0;i<cnt;i+=2){
    int l=ends[i];
    int r=(i+1==cnt)?n:ends[i+1];
    if(pretab[j][r]!=pretab[j][l])return false;
  }
  return true;
}
inline void add(State& s,int j,bool quick){
  if(abortGraph)return;
  if(quick&&(j<0||j>=n||low[j]>currentTime||high[j]<currentTime))return;
  ++explored;if(edges&&!valid(j))return;
  W key=insertPoint(j);
  int index=(key*0x9e3779b97f4a7c15ULL)>>(64-19);
  while(mark[index]==cold&&layer[slot^1][owner[index]].key!=key) index=(index+1)&(Mhash-1);
  if(ns>=Mstates||nl>=Mlinks||top>=Mtrace){reason="capacity";abortGraph=true;return;}
  if(mark[index]!=cold){
    mark[index]=cold;owner[index]=ns;
    layer[slot^1][ns++]={key,s.sum+job[order[j]].tok,-1};
  }
  State&dest=layer[slot^1][owner[index]];
  V best=neg;int p=-1;
  for(int i=s.last;i!=-1;){
    const Label &g=labels[slot][i];V c=g.score+weight[j][g.last];
    if(c>best){best=c;p=g.trace;}
    i=g.previous;
    ++touched;
  }
  back[top]=(p<<9)|j;
  labels[slot^1][nl]={best-rate[j]*s.sum,dest.last,nl,j};dest.last=nl++;++top;
}
void expand(State&s){
  W x=s.key;cnt=(63-__builtin_clzll(x))/9;
  for(int i=cnt-1;i>=0;i--){ends[i]=x&511;x>>=9;}
  int must=-1;
  for(int i=0;i<dueCount[currentTime];i++)if(!has(due[currentTime][i])){
    if(must>=0)return;must=due[currentTime][i];
  }
  if(cnt==limitq){
    for(int i=0;i<cnt;i++){
      int j=ends[i]-(i&1);
      if(i%2&&ends[i]-1==ends[i-1])continue;
      if(must<0||must==j)add(s,j,true);
    }
  }else if(must>=0)add(s,must,true);
  else{
    for(int i=0;i<(n+63)/64;i++){
      W mask=allowByTime[currentTime][i] & ~suffix[ends[cnt-1]][i];
      if(cnt>=3)mask&=~forbidden[ends[0]][ends[1]][i];
      if(cnt>=5)mask&=~forbidden[ends[2]][ends[3]][i];
      for(;mask;mask&=mask-1){
        int j=i*64+__builtin_ctzll(mask);
        bool unvisited=(j>=ends[cnt-1])||(cnt>=3&&j>=ends[0]&&j<ends[1])||(cnt>=5&&j>=ends[2]&&j<ends[3]);
        if(unvisited)add(s,j,false);
      }
    }
  }
}
Out solve(int k,int eta,double until){
  endtime=until;abortGraph=false;limitq=2*k+1;top=0;reason="ok";
  if(k<1||k>3)abort();
  prep();V h=max(1,Q+base.arcs.gain);
  memset(dueCount,0,sizeof dueCount);memset(ncand,0,sizeof ncand);
  for(int i=0;i<n;i++){
    int z=order[i];
    low[i]=Lo[z];high[i]=Hi[z];due[high[i]][dueCount[high[i]]++]=i;
    for(int t=low[i];t<=high[i];t++)roots[t][ncand[t]++]=i;
    for(int j=0;j<n;j++){
      int a=order[j];Link l=arc[a][z];
      weight[i][j]=(V(500000)*l.gain-h*l.risk)*capB;
      pretab[i][j+1]=pretab[i][j]+preds[z][a];
    }
    rate[i]=h*500000*eta*job[z].fee;
  }
  for(int j=0;j<n;j++){
    for(int h=0;h<n;h++)if(preds[order[j]][order[h]])forbidden[h][h+1][j>>6]|=W(1)<<(j&63);
    for(int t=low[j];t<=high[j];t++)allowByTime[t][j>>6]|=W(1)<<(j&63);
  }
  for(int l=0;l<n;l++)for(int y=l+2;y<=n;y++)for(int i=0;i<8;i++)forbidden[l][y][i]=forbidden[l][y-1][i]|forbidden[y-1][y][i];
  for(int l=0;l<=n;l++)for(int i=0;i<8;i++)suffix[l][i]=forbidden[l][n][i];
  slot=0;ns=1;nl=1;layer[0][0]={512,0,0};labels[0][0]={0,-1,0,n};
  for(currentTime=0;currentTime<n;currentTime++){
    tr0[currentTime]=top;int size=ns;ns=nl=0;++cold;
    for(int i=0;i<size;i++){
      ++visited;
      if((visited&1023)==0&&sec()>=endtime){abortGraph=true;reason="time";break;}
      expand(layer[slot][i]);if(abortGraph)break;
    }
    if(abortGraph)return {0,false,-1};
    if(!ns)abort();
    slot^=1;
  }
  if(ns!=1||layer[slot][0].key!=(512ULL|n))abort();
  Out winner={neg,true,-1};
  for(int i=layer[slot][0].last;i>=0;i=labels[slot][i].previous){
    const auto&lab=labels[slot][i];
    if(lab.score>winner.val)winner={lab.score,true,lab.trace};
  }
  Seq z(n);int p=winner.trace;
  for(int t=n-1;t>=0;t--){if(p<0)abort();int h=back[tr0[t]+p];z[t]=order[h&511];p=h>>9;}
  Sol r=eval(z);
  if(r.bill==INF||winner.val!=(V(500000)*r.arcs.gain-h*r.arcs.risk)*capB-h*500000*eta*(r.bill-fixedBill))abort();
  V old=(V(500000)*base.arcs.gain-h*base.arcs.risk)*capB-h*500000*eta*(base.bill-fixedBill);
  if(old>winner.val)abort();
  cerr<<" margin="<<(double)(winner.val-old)/capB/500000<<" bill="<<r.bill<<" real="<<utility(r);
  if(r.bill<=capB&&utility(r)>utility(base)+1.e-13L)order=z,base=r,++steps;
  return winner;
}
void show(V v){if(v<0){cerr<<'-';v=-v;}string s;do{s+=char('0'+v%10);v/=10;}while(v);reverse(s.begin(),s.end());cerr<<s;}
}
int main(int argc,char**argv){
  using namespace eject;
  if(argc!=3)return 2;
  AstraTextReader in;if(!in.load()||!in.finish())return 2;
  order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
  base=eval(order);if(base.bill>capB)return 3;
  long double orig=utility(base);int k=getenv("ISLANDS")?atoi(getenv("ISLANDS")):2;
  Seq anchor=order;int mode=getenv("LANES")?atoi(getenv("LANES")):1;
  vector<int> groups(n);int lanes=k+1;
  if(mode==1){for(int x=0;x<n;x++)groups[x]=x%lanes;}
  else if(mode==2){
    Seq sorted=anchor;
    stable_sort(sorted.begin(),sorted.end(),[](int i,int j){return job[i].tok*job[j].fee<job[j].tok*job[i].fee;});
    for(int i=0;i<n;i++)groups[sorted[i]]=i*lanes/n;
    vector<int> q=groups;for(int i=0;i<n;i++)groups[i]=q[anchor[i]];
  }else if(mode==3){
    int size[8]={},lane[N]={};
    for(int t=0;t<n;t++){
      int i=anchor[t],who=min_element(size,size+lanes)-size;
      if(!pre[i].empty())who=lane[pre[i].front()];
      lane[i]=groups[t]=who;++size[who];
    }
  }else if(mode==4){
    int size[8]={},lane[N]={};int saved[8];fill_n(saved,8,-1);
    for(int t=0;t<n;t++){
      int i=anchor[t],who=0,b=-100000000;
      for(int z=0;z<lanes;z++){
        int score=-size[z];
        if(saved[z]>=0&&preds[i][saved[z]])score+=n;
        if(score>b)b=score,who=z;
      }
      saved[who]=i;lane[i]=groups[t]=who;++size[who];
    }
  }
  order.clear();for(int i=0;i<lanes;i++)for(int t=0;t<n;t++)if(groups[t]==i)order.push_back(anchor[t]);
  auto ans=sparse::solve(k,1,string(argv[2])=="test"?5:atof(argv[2]));
  if(!sparse::steps)order=anchor;cerr<<" lanes="<<mode;
  if(ans.ok){cerr<<" best=";sparse::show(ans.val);}
  for(int i:order)cout<<i+1<<" ";cout<<"\n";
  cerr<<fixed<<setprecision(12)<<" k="<<k<<" complete="<<ans.ok<<" reason="<<sparse::reason<<" states="<<sparse::visited<<" labels="<<sparse::top<<" updates="<<sparse::touched<<" tried="<<sparse::explored<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}
