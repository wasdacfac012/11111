// Conditioned block order ZDD over maximal antichains, for Astra routing.
namespace contract16 {
using namespace routing;
using Wide=__int128;
struct Family {
  static constexpr int M=Max+1, W=(M+63)/64;
  static constexpr Wide NEG=-(Wide(1)<<120);
  using Bits=array<unsigned long long,W>;
  struct Edge{int task,low,high,sets,labels,extraT,extraN;};
  struct Block {int first,last,size,lo,hi;I64 tok,fee;};
  vector<Edge> graph;
  vector<array<unsigned short,M>> step;
  map<Bits,int> seen;
  vector<Wide> value;
  vector<unsigned> trace;
  vector<int> head;
  int root,m,H,cap,order[M],begin[M],chain[M];
  double until;
  Block block[M];
  Bits down[M],cover[M],prefix[M];
  Wide gain[M][M],top;
  Seq route;
  static void add(Bits& x,int j){x[j>>6]|=1ULL<<(j&63);}
  static void del(Bits& x,int j){x[j>>6]&=~(1ULL<<(j&63));}
  static bool has(const Bits& x,int j){return (x[j>>6]>>(j&63))&1;}
  static int maxbit(const Bits& x){
    for(int i=W-1;i>=0;i--)if(x[i])return 64*i+63-__builtin_clzll(x[i]);
    return -1;
  }
  static Bits remaining(Bits a,const Bits& b){for(int i=0;i<W;i++)a[i]&=~b[i];return a;}
  static Bits unite(Bits a,const Bits& b){for(int i=0;i<W;i++)a[i]|=b[i];return a;}
  static Bits both(Bits a,const Bits& b){for(int i=0;i<W;i++)a[i]&=b[i];return a;}
  int node(Bits C){
    int x=maxbit(C);if(x<0)return 0;
    auto found=seen.find(C);if(found!=seen.end())return found->second;
    Bits lo=C;del(lo,x);
    int a=node(lo);if(a<0)return -1;
    int b=node(remaining(C,down[x]));if(b<0)return -1;
    int labs=graph[a].labels+graph[b].labels+graph[b].sets;
    if(labs>=cap||graph.size()>26000)return -1;
    int t=0,p=0;
    for(Bits y=both(C,down[x]);;){
      int j=maxbit(y);if(j<0)break;del(y,j);
      t+=block[j].tok;p+=block[j].size;
    }
    int k=int(graph.size());
    if((k&127)==0&&sec()>until)return -1;
    seen.emplace(C,k);graph.push_back({x,a,b,graph[a].sets+graph[b].sets,labs,t,p});
    step.push_back(step[a]);step.back()[x]=k;
    return k;
  }
  bitset<M> locked;
  int which[M];
  int prepare(const vector<Seq>& P,bool merge=true){
    if(P.empty())return -1;
    auto&A=P.front();
    m=0;Bits mask{};
    for(int i=0;i<n;i++){
      order[i]=A[i];
      if(!merge||i==0||!locked[i]){
        ++m;block[m]={A[i],A[i],0,0,n,0,0};begin[m]=i;add(mask,m);
      }
      auto& q=block[m];q.last=A[i];which[A[i]]=m;
      q.lo=max(q.lo,Lo[A[i]]-q.size);q.hi=min(q.hi,Hi[A[i]]-q.size);
      q.size++;q.tok+=job[A[i]].tok;q.fee+=job[A[i]].fee;
    }
    // Contracted order stays topological. Add any pair order implied
    // by the two start windows, then inherit lower sets transitively.
    for(int x=1;x<=m;x++){
      auto&z=block[x];down[x]={};add(down[x],x);
      for(int i=begin[x];i<begin[x]+z.size;i++)
         for(int t:pre[order[i]])if(which[t]!=x)add(down[x],which[t]);
      for(int y=1;y<x;y++)if(z.lo+z.size>block[y].hi||has(down[x],y))
         down[x]=unite(down[x],down[y]);
    }
    for(int x=1;x<=m;x++){
      Bits c=down[x];del(c,x);cover[x]={};
      while(true){
        int y=maxbit(c);if(y<0)break;
        add(cover[x],y);c=remaining(c,down[y]);
      }
    }
    graph.clear();seen.clear();step.clear();step.emplace_back();
    graph.push_back({-1,0,0,1,0,0,0});return root=node(mask);
  }
  Seq threshold(const Seq& ref,const Seq& ranking,int limit,double stop){
     int lo=0,hi=n-1;until=stop;cap=min(limit,3000000);
     const vector<Seq> P{ref};
     while(lo<hi&&sec()<until){
        int k=(lo+hi)/2;locked.reset();for(int j=0;j<k;j++)locked.set(ranking[j]);
        if(prepare(P)<0)lo=k+1;
        else hi=k;
     }
     if(sec()>=until)return {};
     locked.reset();for(int j=0;j<hi;j++)locked.set(ranking[j]);
     if(!solve(P,stop,limit))return {};
     return route;
  }
  int number(Bits maximal) const{
    int k=root,r=0;
    while(true){
      int x=maxbit(maximal);if(x<0)break;
      int v=step[k][x];assert(v);
      r+=graph[graph[v].low].sets;k=graph[v].high;del(maximal,x);
    }
    return r;
  }
  bool walk(int d,int id,int u,int tok,int len,Bits maxs){
    if((id&1023)==0&&sec()>until)return false;
    if(d){
      assert(id==int(head.size())-1);
      Bits suffix{};
      for(int i=d;i>0;i--){
        int x=chain[i];auto&h=block[x];
        Wide best=NEG;int from=0;
        if(h.lo<=len-h.size&&len-h.size<=h.hi){
          Bits other=unite(prefix[i-1],suffix);
          auto ant=unite(maxs,remaining(cover[x],other));del(ant,x);
          int s=number(ant);assert(s<id);
          for(int z=head[s];z<head[s+1];z++)if(value[z]!=NEG){
            Wide w=value[z]+gain[trace[z]&511][x];
            if(w>best){best=w;from=z;}
          }
          if(best!=NEG)best-=Wide(tok-h.tok)*h.fee*500000*H;
        }
        value.push_back(best);trace.push_back(x|(unsigned(from)<<9));
        suffix=unite(suffix,down[x]);
      }
      head.push_back(value.size());
    }
    int c=0;unsigned short choices[M];
    for(int k=u;k;k=graph[k].low)choices[c++]=k;
    while(c){int k=choices[--c];
      const auto& z=graph[k];int x=z.task;
      chain[d+1]=x;prefix[d+1]=unite(prefix[d],down[x]);
      Bits a=maxs;add(a,x);
      if(!walk(d+1,id+graph[z.low].sets,z.high,tok+z.extraT,len+z.extraN,a))return false;
    }
    return true;
  }
  Seq path(int z) const{
    Seq p;
    while(z){
      int x=trace[z]&511;
      for(int t=begin[x]+block[x].size-1;t>=begin[x];t--)p.push_back(order[t]);
      z=trace[z]>>9;
    }
    reverse(p.begin(),p.end());return p;
  }
  double score(const Sol& x) const{
    if(x.bill>capB)return -1;
    return (Q+x.arcs.gain)*exp(-x.bill*invB-x.arcs.risk/500000.);
  }
  bool solve(const vector<Seq>& P,double stop,int limit=1600000,bool merge=true){
    if(P.empty())return false;
    until=stop;cap=min(3000000,limit);
    double record=-1;
    for(auto& p:P){
      auto s=eval(p);if(s.bill>capB)return false;
      double y=score(s);if(y>record){record=y;route=p;H=max(1,Q+s.arcs.gain);}
    }
    if(prepare(P,merge)<0||sec()>until)return false;
    for(int x=1;x<=m;x++)for(int y=0;y<=m;y++){
      if(!y){gain[y][x]=0;continue;}
      auto e=arc[block[y].last][block[x].first];
      gain[y][x]=(Wide(e.gain)*500000-Wide(e.risk)*H)*capB;
    }
    int labels=graph[root].labels+1;
    value.clear();trace.clear();head.clear();
    value.reserve(labels);trace.reserve(labels);head.reserve(graph[root].sets+1);
    value.push_back(0);trace.push_back(0);head.push_back(0);head.push_back(1);
    prefix[0]={};
    if(!walk(0,0,root,0,0,{}))return false;
    assert(int(value.size())==labels&&int(head.size())==graph[root].sets+1);
    top=NEG;
    for(int z=head[head.size()-2];z<labels;z++)if(value[z]!=NEG){
      top=max(top,value[z]);
      auto p=path(z);double y=score(eval(p));if(y>record){record=y;route=move(p);}
    }
    return true;
  }
};
}
