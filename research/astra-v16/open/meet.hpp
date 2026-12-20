// Exact scalar optimizer over the intersection order of two legal parent paths.
// Include after the project's "routing" definitions. No global workspace.
namespace meet16 {
using namespace routing;
using Wide=__int128;
struct Product {
  static constexpr int M=Max+2;
  static constexpr Wide NEG=-(Wide(1)<<120);
  struct Endpoint {short tail;int from;};
  struct Block {int first,last,size,lo,hi;I64 tok,fee;};
  // The empty antichain has integer rank zero. Indices of real blocks start at 1.
  int m,units[M],rankB[M],cnt[M],nc[M],offset[M][M];
  int prefT[M][M],prefN[M][M];
  int reach[M][M],acount[M][M],bcount[M][M],seg[M][M];
  vector<int> list[M],exposed[M];
  Block block[M]; Wide weight[M][M]; 
  int H,cur[M],num,states,nodes;
  bool stop;
  double deadline;
  vector<int> head;
  vector<Wide> best;
  vector<Endpoint> trace;
  Wide optimum;
  Seq route;
  int order[M];
  int init(const Seq&A,const Seq&B,int cap,bool merge=true) {
    m=0;
    if(A.size()!=size_t(n)||B.size()!=size_t(n))return 0;
    int pos[M];
    for(int i=0;i<n;i++)pos[B[i]]=i;
    for(int i=0;i<n;i++){
      order[i]=A[i];
      if(!merge||!i||pos[A[i]]!=pos[A[i-1]]+1){
        block[++m]={A[i],A[i],0,0,n,0,0};units[m]=i;
      }
      auto& q=block[m];q.last=A[i];
      q.lo=max(q.lo,Lo[A[i]]-q.size);q.hi=min(q.hi,Hi[A[i]]-q.size);
      q.size++;q.tok+=job[A[i]].tok;q.fee+=job[A[i]].fee;
    }
    for(int x=1;x<=m;x++)rankB[x]=pos[block[x].first]+1;
    rankB[m+1]=0;nodes=1;states=1;
    for(int y=1;y<=m+1;y++) {
      list[y].clear();cnt[y]=1;nc[y]=1;
      for(int x=1;x<y;x++)if(rankB[x]>rankB[y]){
        offset[x][y]=cnt[y];list[y].push_back(x);
        nc[y]+=nc[x]+cnt[x];cnt[y]+=cnt[x];
        if(nc[y]>cap+cnt[y])return 0;
      }
      if(y<=m){nodes+=nc[y];states+=cnt[y];if(nodes>cap)return 0;}
      offset[0][y]=0;
    }
    return nodes;
  }
  void precompute(){
    for(int x=1;x<=m;x++){
      auto& row=exposed[x];row.clear();
      int top=0;
      for(int z=x-1;z>0;z--)if(rankB[z]>top&&rankB[z]<rankB[x]){
        top=rankB[z];row.push_back(z);
      }
      seg[x][0]=0;
      for(int h=1;h<(int)row.size();h++)seg[x][h]=seg[x][h-1]+offset[row[h]][row[h-1]];
      int count=0;
      for(int z=x-1;z>=0;z--){
        while(count<(int)row.size()&&row[count]>z)++count;
        acount[x][z]=count;
      }
      count=0;
      for(int b=0;b<=n;b++){
        while(count<(int)row.size()&&rankB[row[count]]<=b)++count;
        bcount[x][b]=count;
        prefT[x][b]=prefT[x-1][b]+(rankB[x]<=b?block[x].tok:0);
        prefN[x][b]=prefN[x-1][b]+(rankB[x]<=b?block[x].size:0);
      }
      for(int y=0;y<=m;y++){
        if(!y){weight[y][x]=0;continue;}
        auto e=arc[block[y].last][block[x].first];
        weight[y][x]=(Wide(e.gain)*500000-Wide(e.risk)*H)*capB;
      }
    }
  }
  int erase(int r,int idx)const{
    int x=cur[idx],y=cur[idx-1],z=cur[idx+1];
    r-=offset[x][y]+offset[z][x];
    int l=bcount[x][rankB[y]],u=acount[x][z];
    if(l>=u)return r+offset[z][y];
    int first=exposed[x][l],last=exposed[x][u-1];
    return r+offset[first][y]+seg[x][u-1]-seg[x][l]+offset[z][last];
  }
  void walk(int d,int r,int tokens,int size){
    if((r&2047)==0&&sec()>deadline){stop=true;return;}
    if(d){
      assert(r==int(head.size())-1);cur[d+1]=0;
      for(int k=1;k<=d;k++){
        int x=cur[k],s=erase(r,k);
        assert(s<r);
        Wide val=NEG;int parent=-1;
        auto& h=block[x];
        if(h.lo<=size-h.size&&size-h.size<=h.hi){
          for(int z=head[s];z<head[s+1];z++)if(best[z]!=NEG){
            Wide key=best[z]+weight[trace[z].tail][x];
            if(key>val){val=key;parent=z;}
          }
          if(parent!=-1)val-=Wide(tokens-h.tok)*h.fee*500000*H;
        }
        best.push_back(val);trace.push_back({short(x),parent});
      }
      head.push_back(best.size());
    }
    int y=cur[d];
    for(int x:list[y]){
      cur[d+1]=x;
      int a=rankB[x],b=rankB[y];
      walk(d+1,r+offset[x][y],tokens+prefT[x][a]-prefT[x][b],size+prefN[x][a]-prefN[x][b]);
      if(stop)return;
    }
  }
  Seq path(int z)const{
    Seq perm;
    while(z>0){
      int x=trace[z].tail;
      if(!x||trace[z].from<0)return {};
      for(int t=units[x]+block[x].size-1;t>=units[x];t--)perm.push_back(order[t]);
      z=trace[z].from;
    }
    reverse(perm.begin(),perm.end());return perm;
  }
  double score(const Sol& q)const{
    if(q.bill>capB)return -1;
    return double(Q+q.arcs.gain)*exp(-q.bill*invB-q.arcs.risk/500000.);
  }
  bool solve(const Seq&A,const Seq&B,double until,int cap=2000000,bool merge=true){
    auto a=eval(A),b=eval(B);if(a.bill>capB||b.bill>capB)return false;
    route=score(a)>=score(b)?A:B;
    H=max(1,Q+eval(route).arcs.gain);
    deadline=until;stop=false;
    if(!init(A,B,cap,merge))return false;
    precompute();
    head.clear();best.clear();trace.clear();
    head.reserve(states+1);best.reserve(nodes);trace.reserve(nodes);
    head.push_back(0);head.push_back(1);trace.push_back({0,-1});best.push_back(0);
    cur[0]=m+1;walk(0,0,0,0);if(stop)return false;
    assert(int(head.size())==states+1&&int(best.size())==nodes);
    optimum=NEG;double curScore=score(eval(route));
    for(int z=head[states-1];z<head[states];z++){
      optimum=max(optimum,best[z]);if(best[z]==NEG)continue;
      auto p=path(z);auto v=eval(p);double alt=score(v);if(alt>curScore){route=move(p);curScore=alt;}
    }
    return true;
  }
};
}
