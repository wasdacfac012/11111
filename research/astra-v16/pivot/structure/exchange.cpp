#include "../../global/reader.hpp"
using namespace routing;
using Bits=bitset<Max>;
constexpr double BAD=-1.e91;
static double score(const Seq&p){
 auto a=eval(p);if(a.bill>capB)return -1.;
 return 100.*(Q+a.arcs.gain)/(Q+100000*(n-1))*exp(-a.bill*invB-a.arcs.risk/500000.);
}
struct Search{
 struct Group{int start,size;I64 before,after,bill;double old;};
 struct Arc{double val=BAD;unsigned code=0;};
 struct Path{double val=BAD;int prev;bitset<256> seen;};
 struct Cycle{double merit;Seq items;};
 mt19937 g{1527911};
 vector<Seq> parents;
 vector<Group>b;
 Seq choices,adj[Max],p,initial,champ;
 Bits support[Max];
 int index[Max],owner[Max];
 double w[Max][Max],rate,H,until,high,origin;
 Arc e[Max][Max];
 Path dp[28][Max];
 vector<Cycle> cycles;
 long long rounds=0,arcs=0,closed=0,valid=0,success=0;
 int volume=1; Seq novel,wide; double bestNovel=-1.,bestWide=-1.; int maxlen=0,maxnew=0,maxdelta=0,used=0;
 int countNew(const Seq&v){
    int l=n,d=0;for(int j:v)d+=!support[l][j],l=j;return d+!support[l][n];
 }
 void split(int width){
    b.clear();choices.clear();fill_n(owner,n,-1);
    I64 pref[Max]{},suf[Max]{};for(int i=0;i<n;i++)index[p[i]]=i,pref[i+1]=pref[i]+job[p[i]].tok;
    for(int i=n-1;i>=0;i--)suf[i]=suf[i+1]+job[p[i]].fee;
    for(int l=g()%width;l+1<n;){
       int h=min(n-l,width);Group a{l,h,pref[l],suf[l+h],0,0};
       I64 t=0;
       for(int i=l;i<l+h;i++){
          int x=p[i];owner[x]=b.size();if(i+volume<=l+h)choices.push_back(x);
          a.old+=w[i?p[i-1]:n][x];a.bill+=t*job[x].fee;t+=job[x].tok;
       }
       a.old+=w[p[l+h-1]][l+h<n?p[l+h]:n];b.push_back(a);l+=h+1;
    }
    for(int x:choices){adj[x].clear();for(int y:choices)e[x][y].val=BAD;}
 }
 void makeArc(int x,int y){
    auto &a=b[owner[y]];int l=a.start,h=a.size;
    Load d{};
    for(int t=0;t<volume;t++){
       int u=p[index[x]+t];if(Hi[u]<l||Lo[u]>=l+h)return;
       d=d+job[u]-job[p[index[y]+t]];
    }
    int orig[5];for(int i=0;i<h;i++)orig[i]=l+i>=index[y]&&l+i<index[y]+volume?p[index[x]+l+i-index[y]]:p[l+i];
    int req[5]{},allowed[5]{};
    for(int j=0;j<h;j++){
       int v=orig[j];for(int i=0;i<h;i++){
          if(preds[v][orig[i]])req[j]|=1<<i;
          if(l+i>=Lo[v]&&l+i<=Hi[v])allowed[i]|=1<<j;
       }
    }
    double best=BAD;unsigned code=0;
    int left=l?p[l-1]:n,right=l+h<n?p[l+h]:n;
    auto walk=[&](auto&&self,int t,int last,int mask,I64 tok,double val,unsigned path)->void{
        if(t==h){val+=w[last][right];if(val>best)best=val,code=path;return;}
        for(int s=allowed[t]&~mask;s;s&=s-1){
           int k=__builtin_ctz(s);if(req[k]&~mask)continue;int u=orig[k];
           self(self,t+1,u,mask|(1<<k),tok+job[u].tok,val+w[last][u]-rate*(tok*job[u].fee),path*8+k);
        }
    };
    walk(walk,0,left,0,0,0.,0);
    if(best<=BAD/2)return;

    best-=a.old+rate*(a.before*d.fee+a.after*d.tok-a.bill-.5*d.fee*d.tok);
    e[x][y]={best,code};arcs++;
 }
 bool construct(){
   for(int x:choices){
      if(sec()>until)return false;
      int lo=0,hi=n-1;
      for(int v:pre[x])if(owner[v]<0)lo=max(lo,index[v]+1);
      for(int v:post[x])if(owner[v]<0)hi=min(hi,index[v]-1);
      for(int y:choices)if(owner[y]!=owner[x]){
         auto&c=b[owner[y]];if(c.start>hi||c.start+c.size<=lo)continue;
         makeArc(x,y);
         if(e[x][y].val>BAD/2)adj[x].push_back(y);
      }
      auto &a=adj[x];int m=min<int>(a.size(),10);
      partial_sort(a.begin(),a.begin()+m,a.end(),[&](int u,int v){return e[x][u].val>e[x][v].val;});
      a.resize(m);
   }
   return true;
 }
 void put(Seq&v,const Seq&cycle){
   int x=cycle.back();
   for(int y:cycle){
      auto&a=b[owner[y]];unsigned code=e[x][y].code;
      for(int j=a.size-1;j>=0;j--){
          int u=p[a.start+(code&7)];v[a.start+j]=(index[u]>=index[y]&&index[u]<index[y]+volume?p[index[x]+index[u]-index[y]]:u);code>>=3;
      }
      x=y;
   }
 }
 double probe(const Seq&q){
    auto f=score(q);if(f<0)return f;
    valid++;int k=countNew(q);
    maxnew=max(maxnew,k);if(k>=3&&f>bestNovel)bestNovel=f,novel=q; if(k>=7&&f>bestWide)bestWide=f,wide=q;
    if(f>high+1e-11){high=f;champ=q;used=k;success++;}
    return f;
 }
 void path(int start,int cap){
    for(int t=0;t<=cap;t++)for(int y:choices)dp[t][y].val=BAD;
    auto&s=dp[0][start];s.val=0;s.seen.reset();s.seen.set(owner[start]);
    for(int t=0;t<cap;t++){
      int last=-1;double z=BAD;
      for(int x:choices){
        auto &a=dp[t][x];if(a.val<=BAD/2)continue;
        if(t&&e[x][start].val>BAD/2&&a.val+e[x][start].val>z)last=x,z=a.val+e[x][start].val;
        for(int y:adj[x])if(!a.seen[owner[y]]){
           double v=a.val+e[x][y].val;auto&c=dp[t+1][y];
           if(v>c.val)c.val=v,c.prev=x,c.seen=a.seen,c.seen.set(owner[y]);
        }
      }
      if(last>=0){
         Seq cycle(t+1);for(int j=t;j>=0;j--){cycle[j]=last;if(j)last=dp[j][last].prev;}
         maxlen=max(maxlen,t+1);closed++;
         if(z>-90000||g()%8==0)cycles.push_back({z,move(cycle)});
      }
    }
 }
 void test(){
    sort(cycles.begin(),cycles.end(),[](auto&a,auto&b){return a.merit>b.merit;});
    Seq merged=p;bitset<256> marked;double best=score(p);int count=0;
    for(auto&c:cycles){
       if(count++>=180||sec()>until)break;
       Seq v=p;put(v,c.items);double z=probe(v);
       if(z<0)continue;
       auto take=marked;bool good=true;
       for(int y:c.items){if(take[owner[y]])good=false;take.set(owner[y]);}
       if(!good)continue;
       auto t=merged;put(t,c.items);double f=probe(t);
       if(f>best+1.e-11)merged=t,marked=take,best=f;
    }
 }
 void run(double stop){
    until=stop;origin=high=score(initial);champ=initial;
    for(auto&v:parents){int x=n;for(int y:v)support[x].set(y),x=y;support[x].set(n);}
    if(parents.empty())throw runtime_error("empty pool");
    double parentBest=origin;
    for(auto&v:parents)if(score(v)>high)high=score(v),champ=v;
    parentBest=high;
    while(sec()<until-.015){
       p=(rounds%4==3?parents[g()%parents.size()]:champ);
       if(rounds%5==1&&!novel.empty())p=novel;
       if(rounds%5==2&&!wide.empty())p=wide;
       auto current=eval(p);H=max(1,Q+current.arcs.gain);
       rate=flat?0.:H*invB*(current.bill>capB*.9999?1+g()%10:1);
       for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]=arc[i][j].gain-H*arc[i][j].risk/500000.;
       volume=1+rounds%2;int width=2+(rounds/2)%3;split(width);
       if(!construct())break;
       cycles.clear();shuffle(choices.begin(),choices.end(),g);
       stable_sort(choices.begin(),choices.end(),[&](int x,int y){
          auto mx=[&](int i){return adj[i].empty()?BAD:e[i][adj[i][0]].val;};
          return mx(x)>mx(y);
       });
       int root=min<int>(choices.size(),28);
       for(int i=0;i<root&&sec()<until;i++)path(choices[i],23);
       test();rounds++;
    }
    if(eval(champ).bill>capB)throw runtime_error("illegal");
    cout<<fixed<<setprecision(12)<<origin<<","<<parentBest<<","<<high<<","<<high-parentBest<<","<<rounds<<","<<arcs<<","<<closed<<","<<valid<<","<<maxlen<<","<<maxnew<<","<<used<<","<<bestNovel<<","<<(novel.empty()?0:countNew(novel))<<","<<bestWide<<","<<(wide.empty()?0:countNew(wide))<<","<<sec()<<"\n";
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(argc!=4||!in.load()||!in.finish())return 2;
 auto s=make_unique<Search>();ifstream f(argv[1]);Seq v(n);set<Seq>seen;
 while(f>>v[0]){
   for(int i=1;i<n;i++)if(!(f>>v[i]))return 3;
   for(int&x:v)--x;
   if(eval(v).bill>capB)return 4;if(seen.insert(v).second)s->parents.push_back(v);
 }
 s->initial=s->parents.at(0);s->run(sec()+atof(argv[2]));
 ofstream z(string(argv[3])+".novel");for(int x:s->novel)z<<x+1<<" ";
 ofstream zz(string(argv[3])+".wide");for(int x:s->wide)zz<<x+1<<" ";
 ofstream g(argv[3]);for(int x:s->champ)g<<x+1<<" ";
}
