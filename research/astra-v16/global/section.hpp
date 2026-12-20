#pragma once
namespace section {
using namespace routing;
using U=uint64_t;
using L=long long;
constexpr int D=60;
struct Search{
 struct Item {
    int a,b,first,last,lo,hi;
    L o=0,p=0,s=0;
    double w=0;
    U pred=0,succ=0;
 };
 Item block[D+1];
 int m,origin,stop,idx[Max],before[D+1][D+1],count[D+1];
 double charge[D+1][D+1],weight[D+1][D+1],red[D+1][D+1],rate,H;
 double floorCost=0,margin;
 bool allowed[D+1][D+1];
 L total;
 int prefix[D],spent=0,maxWork=12000,rounds=0,active=0,updates=0,finished=0;
 long long nodes=0;
 double deadline;
 mt19937 gen;
 Seq ref,best;
 Sol sol;
 double high;
 Search(unsigned seed=15076213):gen(seed){}
 static double value(const Sol&v){if(v.bill>capB)return -1;return 100.*max(n==1?1:0,Q+v.arcs.gain)/max(1,Q+100000*(n-1))*exp(-v.bill*invB-v.arcs.risk/500000.);}
 struct Piece{L x,y;double w,h;};
 Piece basis[D+1];int r=0;
 inline pair<double,double> func(L x)const{
    int l=0,u=r;
    while(l<u){int h=(l+u+1)/2;if(basis[h].x<=x)l=h;else u=h-1;}
    auto a=basis[l];double z=x-a.x;
    return {a.y+z*a.h,a.w+z*(a.y+.5*z*a.h)};
 }
 double debt(int i,L start)const{
    const auto&b=block[i];
    return b.p*double(start-b.s)+b.w+func(start).second-func(start+b.o).second;
 }
 double edge(int i,int j,L start)const{
    return .5*(debt(i,start)+debt(j,start+block[i].o));
 }
 // Boundary costs are fixed. Other domains follow compulsory predecessors
 // and successors of both blocks.
 double low(int i,int j){
    if(i==m)return edge(i,j,0);
    if(j==m)return edge(i,j,total-block[i].o);
    U a=(block[i].pred|block[j].pred)&~(U(1)<<i);
    U b=(block[i].succ|block[j].succ)&~(U(1)<<j);
    L l=0,len=block[i].o+block[j].o,h=total-len;
    for(U z=a;z;z&=z-1)l+=block[__builtin_ctzll(z)].o;
    for(U z=b;z;z&=z-1)h-=block[__builtin_ctzll(z)].o;
    assert(l<=h);
    L base=block[i].p+block[j].p;
    while(l<h){
      L t=(l+h)/2;
      if(func(t+len).first-func(t).first>base)l=t+1;else h=t;
    }
    return min(edge(i,j,l),l?edge(i,j,l-1):1.e100);
 }
 bool matching(){
    double u[D+2]{},v[D+2]{},cost[D+2];
    int mate[D+2],back[D+2];
    fill_n(mate,m+2,-1);
    for(int i=0;i<=m;i++){
      int c=m+1;mate[c]=i;
      fill_n(cost,m+1,1e90);bool seen[D+2]{};
      do{
        seen[c]=true;
        double z=1e80;int next=-1;int row=mate[c];
        for(int j=0;j<=m;j++)if(!seen[j]){
          if(allowed[row][j]){
             double h=-weight[row][j]-u[row]-v[j];
             if(h<cost[j])cost[j]=h,back[j]=c;
          }
          if(cost[j]<z)z=cost[j],next=j;
        }
        if(next<0)return false;
        u[i]+=z;
        for(int j=0;j<=m;j++)if(seen[j])u[mate[j]]+=z,v[j]-=z;else cost[j]-=z;
        c=next;
      }while(mate[c]!=-1);
      while(c!=m+1){mate[c]=mate[back[c]];c=back[c];}
    }
    margin=0;
    for(int i=0;i<=m;i++){
      margin+=weight[mate[i]][i];count[i]=0;
      for(int j=0;j<=m;j++){
         red[i][j]=allowed[i][j]?max(0.,-weight[i][j]-u[i]-v[j]):1e100;
         if(j!=m&&allowed[i][j])before[i][count[i]++]=j;
      }
      sort(before[i],before[i]+count[i],[&](int a,int b){return red[i][a]<red[i][b];});
    }
    return true;
 }
 bool prepare(const Seq&p,Seq cuts,double multiplier=1){
    assert(cuts.size()>=3&&cuts.size()<=D+1);
    auto s=eval(p);ref=p;H=max(1,Q+s.arcs.gain);rate=H*invB*multiplier;
    origin=cuts.front();stop=cuts.back();m=cuts.size()-1;
    block[m]=Item{stop,stop,stop<n?p[stop]:n,origin?p[origin-1]:n,0,n};
    fill_n(idx,n,-1);
    for(int i=0;i<m;i++){
      auto&b=block[i];int l=cuts[i],h=cuts[i+1];
      b=Item{l,h,p[l],p[h-1],origin,stop-(h-l)};
      for(int t=l;t<h;t++){
         int x=p[t];idx[x]=i;
         b.o+=job[x].tok;b.p+=job[x].fee;
         b.lo=max(b.lo,Lo[x]-(t-l));b.hi=min(b.hi,Hi[x]-(t-l));
         for(int z:pre[x])if(idx[z]>=0&&idx[z]<i)b.pred|=(U(1)<<idx[z])|block[idx[z]].pred;
      }
      for(U z=b.pred;z;z&=z-1)block[__builtin_ctzll(z)].succ|=U(1)<<i;
    }
    Seq order(m);iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](int x,int y){return block[x].o*block[y].p<block[y].o*block[x].p;});
    total=0;r=0;L y=0;double w=0;floorCost=0;
    for(int i:order){
       auto&b=block[i];b.s=total;b.w=b.o*(double(y)+b.p*.5);
       floorCost+=total*b.p;
       if(b.o)basis[r++]={total,y,w,double(b.p)/b.o};
       total+=b.o;y+=b.p;w+=b.w;
    }
    basis[r]={total,y,w,0};
    auto link=[&](int i,int j){
       auto z=arc[block[i].last][block[j].first];return z.gain-H*z.risk/500000.;
    };
    for(int i=0;i<=m;i++)for(int j=0;j<=m;j++){
       auto&a=block[i],&b=block[j];
       bool ok=i!=j;
       if(ok&&i==m)ok=b.lo==origin&&!b.pred;
       else if(ok&&j==m)ok=a.hi+a.b-a.a==stop&&!a.succ;
       else if(ok)ok=!(a.pred>>j&1)&&!(a.succ&b.pred)&&max(a.lo+a.b-a.a,b.lo)<=min(a.hi+a.b-a.a,b.hi);
       allowed[i][j]=ok;
       if(ok){charge[i][j]=low(i,j);weight[i][j]=link(i,j)-rate*charge[i][j];}
    }
    if(!matching())return false;
    L tok=0;double old=link(m,0)+link(m-1,m)+rate*floorCost;
    for(int i=0;i<m;i++){
      old-=rate*(tok*block[i].p);
      if(i)old+=link(i-1,i);
      tok+=block[i].o;
    }
    margin-=old;
    return true;
 }
 struct Cached{U mask;int epoch,last;double gap;};
 Cached memory[1<<16]{};
 double highestLeaf=-1e100;
 void visit(U mask,int i,int t,int pos,L token,double gap){
    if(++spent>maxWork)return;
    if(!mask){
       if(red[i][m]>gap+1.e-5)return;
       double value=gap-red[i][m]-rate*(edge(i,m,token-block[i].o)-charge[i][m]);
       highestLeaf=max(highestLeaf,value);
       if(value<=.00001)return;
       Seq q=ref;int l=origin;
       for(int j=0;j<m;j++){
          auto&b=block[prefix[j]];copy(ref.begin()+b.a,ref.begin()+b.b,q.begin()+l);l+=b.b-b.a;
       }
       auto v=eval(q);
       if(Search::value(v)>high+1.e-10){best=q;sol=v;high=Search::value(v);updates++;}
       return;
    }
    unsigned key=unsigned(((mask*0xd6e8feb86659fd93ULL)^(i*0x9e3779b97f4a7c15ULL))>>48);
    auto &c=memory[key];if(c.epoch==rounds&&c.mask==mask&&c.last==i&&c.gap>=gap)return;
    c={mask,rounds,i,gap};
    double own=debt(i,token-block[i].o);
    for(int h=0;h<count[i];h++){
       int j=before[i][h];
       if(red[i][j]>gap+1.e-5||spent>=maxWork)break;
       if(!(mask>>j&1))continue;
       auto&b=block[j];if(pos<b.lo||pos>b.hi||(mask&b.pred))continue;
       double extra=rate*(.5*(own+debt(j,token))-charge[i][j]);
       double z=gap-red[i][j]-extra;
       if(z<-.00001)continue;
       prefix[t]=j;
       visit(mask^(U(1)<<j),j,t+1,pos+b.b-b.a,token+b.o,z);
    }
 }
 Seq search(Seq p,double until){
    best=p;sol=eval(p);high=value(sol);deadline=until;
    while(sec()<until-.003){
       int width=min(n,int(23+gen()%38)),span=min(n,int(width+gen()%(3*width+1)));
       int left=gen()%(n-span+1);Seq cuts{left};
       vector<pair<double,int>> weights;
       H=max(1,Q+sol.arcs.gain);
       for(int a=left+1;a<left+span;a++){
          auto e=arc[best[a-1]][best[a]];
          double priority=e.gain-H*e.risk/500000.+double(gen()%90000);
          weights.push_back({priority,a});
       }
       sort(weights.begin(),weights.end());
       for(int i=0;i<width-1;i++)cuts.push_back(weights[i].second);
       cuts.push_back(left+span);sort(cuts.begin(),cuts.end());
       ++rounds;
       if(!prepare(best,cuts))continue;
       if(margin<.00001)continue;
       active++;spent=0;
       visit((U(1)<<m)-1,m,0,origin,0,margin);
       nodes+=spent;finished+=spent<maxWork;
    }
    return best;
 }
};
}
