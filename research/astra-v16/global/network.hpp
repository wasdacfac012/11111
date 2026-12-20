#pragma once
namespace network{
using namespace routing;
using Mask=bitset<Max>;
struct Curve{
 struct Piece{I64 x,y;double w,h;};
 Piece part[Max+1];
 int r=0;
 double base[Max];I64 total,minbill,coordinate[Max];
 void build(){
    Seq q(n);iota(q.begin(),q.end(),0);
    sort(q.begin(),q.end(),[](int a,int b){return job[a].tok*job[b].fee<job[b].tok*job[a].fee;});
    total=0;I64 y=0;double w=0;r=0;minbill=fixedBill;
    for(int x:q){
       auto [o,p]=job[x];
       minbill+=total*p;
       if(o)part[r++]={total,y,w,double(p)/o};
       coordinate[x]=total;base[x]=o*(y+.5*p)-total*p;w+=o*(y+.5*p);total+=o;y+=p;
    }
    part[r]={total,y,w,0.};
 }
 pair<double,double> F(I64 t)const{
    int l=0,u=r;while(l<u){int m=(l+u+1)/2;if(part[m].x<=t)l=m;else u=m-1;}
    auto a=part[l];double z=t-a.x;
    return {a.y+z*a.h,a.w+z*(a.y+.5*z*a.h)};
 }
};
struct Solver{
 struct Block{
    Mask items,anc,des;
    int count=0,lo=0,hi=0;
    I64 o=0,p=0;
    double q=0,debt=0,prepaid=0;
 };
 struct Snap{int i,j,a,b;Block old;int changes;};
 struct Edit{int i,j;double u,v;};
 vector<Edit> inverse;
 int mateRow[Max],mateCol[Max];
 double leftPrice[Max],rightPrice[Max];
 int ticket=0,seenAt[Max]{},settledAt[Max]{},prior[Max],settled[Max];
 double dist[Max];
 long long repairs=0,relax=0;
#ifdef CHECK_NETWORK
 long long dualChecks=0;
 void verifyAP() {
    for(int a=0;a<=n;a++)if(to[a]<0){
       int b=mateCol[a];
       assert(from[b]<0&&mateRow[b]==a&&edge[a][b]);
       assert(abs(cost[a][b]-leftPrice[a]-rightPrice[b])<1.e-5);
       for(int z:out[a])if(from[z]<0){
          ++dualChecks;assert(cost[a][z]-leftPrice[a]-rightPrice[z]>=-1.e-5);
       }
    }
 }
#endif
 bool dynamic=false,charged=false;
 double reserve[Max][Max];
 double unit(int i,I64 s)const{
    if(i>=n)return 0;
    return job[i].fee*double(s)+potential.base[i]+potential.F(s).second-potential.F(s+job[i].tok).second;
 }
 double prepay(int i,int j)const{
    if(i==n)return max(0.,unit(j,0)*.5);
    if(j==n)return max(0.,unit(i,potential.total-job[i].tok)*.5);
    auto [o,p]=job[i]+job[j];
    I64 l=0,h=potential.total-o;
    while(l<h){
       I64 t=(l+h)/2;
       if(potential.F(t+o).first-potential.F(t).first>p)l=t+1;else h=t;
    }
    auto value=[&](I64 t){return .5*(unit(i,t)+unit(j,t+job[i].tok));};
    return max(0.,l==0?value(l):min(value(l),value(l-1)));
 }
#include "placement.inc"
 double reduced(int i,int j)const{
   return dynamic?max(0.,cost[i][j]-leftPrice[i]-rightPrice[j]):red[i][j];
 }
 void save(int i){
   int j=mateCol[i];
   inverse.push_back({i,j,leftPrice[i],rightPrice[j]});
 }
 void rollback(size_t count){
   while(inverse.size()>count){
      auto e=inverse.back();inverse.pop_back();
      mateCol[e.i]=e.j;mateRow[e.j]=e.i;leftPrice[e.i]=e.u;rightPrice[e.j]=e.v;
   }
 }
 // Remove row i and column j. A shortest alternating path repairs the matching.
 bool force(int i,int j,double&margin){
    if(!dynamic){margin-=red[i][j];return true;}
    if(mateCol[i]==j)return true;
    margin-=reduced(i,j);
    if(!noPrune&&margin<threshold-1e-5)return false;
    int root=mateRow[j],m=0;
    ++repairs;++ticket;
    using Point=pair<double,int>;
    priority_queue<Point,vector<Point>,greater<Point>> open;
    open.push({0.,root});dist[root]=0;seenAt[root]=ticket;
    while(!open.empty()){
       auto [w,x]=open.top();open.pop();
       if(settledAt[x]==ticket)continue;
       if(!noPrune&&w>margin-threshold+1.e-5)return false;
       if(x==i){
          margin-=w;
          save(i);
          for(int t=0;t<m;t++){
             int a=settled[t];save(a);
             double shift=w-dist[a];leftPrice[a]+=shift;rightPrice[mateCol[a]]-=shift;
          }
          int y=mateCol[i];
          for(int z=i;z!=root;z=prior[z]){
             int a=prior[z];mateRow[y]=a;swap(mateCol[a],y);
          }
          assert(y==j);mateCol[i]=j;mateRow[j]=i;
          return true;
       }
       settledAt[x]=ticket;settled[m++]=x;relax++;
       for(int y:out[x])if(from[y]<0&&y!=j){
          int z=mateRow[y];if(settledAt[z]==ticket)continue;
          double v=w+reduced(x,y);
          if(seenAt[z]!=ticket||v<dist[z]){
             seenAt[z]=ticket;dist[z]=v;prior[z]=x;open.push({v,z});
          }
       }
    }
    return false;
 }
 struct Degree{
    int count=0,other=0;
    void add(int i){count++;other^=i;}
    void del(int i){count--;other^=i;}
 };
 Curve potential;
 Block frag[Max+1];
 Snap stack[Max];int locked=0;
 int to[Max],from[Max],first[Max+1],last[Max+1];
 Degree rows[Max],cols[Max];
 Seq out[Max],in[Max];
 Mask edge[Max];
 double cost[Max][Max],red[Max][Max],upper,rate,H,until;
 bool noPrune=false,inner=false,orderBranch=false;
 bool defects=false;
 int orig[Max],rev[Max],order[Max];
 long long completed=0;
 int mode=0,seen=0,nodeLimit=50000,wins=0,solves=0,leaves=0,added=0;
 long long calls=0,steps=0;
 double anchorScore,bestScore,maximumScalar=-1e100,threshold=0;
 Seq best,anchor;
 double points(const Sol&a)const{
    if(a.bill>capB)return -1;
    return 100.*max(n==1?1:0,Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.arcs.risk/500000.-a.bill*invB);
 }
 void clear(const Seq&p){
    best=anchor=p;auto e=eval(p);anchorScore=bestScore=points(e);
    H=max(1,Q+e.arcs.gain);rate=H*invB;
    potential.build();
    for(int i=0;i<=n;i++){
       edge[i].reset();out[i].clear();in[i].clear();
       for(int j=0;j<=n;j++)cost[i][j]=H*arc[i][j].risk/500000.-arc[i][j].gain;
    }
    added=0;threshold=0;maximumScalar=-1e100;add(p);
    iota(order,order+n+1,0);
    int last=n;for(int x:p){orig[last]=x;rev[x]=last;last=x;}
    orig[last]=n;rev[n]=last;
 }
 void insert(int i,int j){
    if(edge[i][j])return;
    out[i].push_back(j);in[j].push_back(i);edge[i].set(j);added++;
 }
 void add(const Seq&q){int prev=n;for(int y:q){insert(prev,y);prev=y;}insert(prev,n);}
 void assign(){
    for(int i=0;i<=n;i++)for(int j:out[i]){
      reserve[i][j]=joint?jointCharge(i,j):(charged?prepay(i,j):0.);
      cost[i][j]=H*arc[i][j].risk/500000.-arc[i][j].gain+rate*reserve[i][j];
    }
    double u[Max]{},v[Max]{},w[Max];int mate[Max+1],via[Max];
    fill_n(mate,n+2,-1);
    for(int i=0;i<=n;i++){
       int c=n+1;mate[c]=i;Mask done,live;
       double offset=0;double start[Max];Seq visited;
       do{
         int a=mate[c],next=-1;double d=1e100;
         for(int j:out[a])if(!done[j]){
            double h=cost[a][j]-u[a]-v[j]+offset;
            if(!live[j]||h<w[j]){live[j]=1;w[j]=h;via[j]=c;}
         }
         for(int j=live._Find_first();j<=n;j=live._Find_next(j))if(w[j]<d){d=w[j];next=j;}
         assert(next!=-1);c=next;offset=d;start[c]=offset;live[c]=0;done[c]=1;
         visited.push_back(c);
       }while(mate[c]!=-1);
       u[i]+=offset;
       for(int j:visited)if(mate[j]!=-1){
          double d=offset-start[j];u[mate[j]]+=d;v[j]-=d;
       }
       while(c!=n+1){mate[c]=mate[via[c]];c=via[c];}
    }
    inverse.clear();upper=0;
    for(int i=0;i<=n;i++){
       upper-=cost[mate[i]][i];mateRow[i]=mate[i];mateCol[mate[i]]=i;leftPrice[i]=u[i];rightPrice[i]=v[i];
       for(int j:out[i]){
          red[i][j]=cost[i][j]-u[i]-v[j];
          assert(red[i][j]>-1e-5);red[i][j]=max(0.,red[i][j]);
       }
       sort(out[i].begin(),out[i].end(),[&](int x,int y){return red[i][x]<red[i][y];});
    }
    auto e=eval(anchor);
    upper-=e.arcs.gain-H*e.arcs.risk/500000.;
    upper+=rate*(e.bill-potential.minbill-(joint?paid:0.));
    threshold=-(rate-H*invB)*(capB-e.bill);
 }
 void initialize(){
    for(int i=0;i<=n+1;i++){
       auto&f=frag[i];f=Block{};first[i]=last[i]=i;
       if(i<n){
          f.items.set(i);f.anc=preds[i];f.des=succs[i];
          f.lo=Lo[i];f.hi=Hi[i];f.count=1;f.o=job[i].tok;f.p=job[i].fee;f.q=potential.base[i]-(joint?rho[i]:0.);
       }
       if(i>n){f.lo=f.hi=n;continue;}
       rows[i]={};cols[i]={};to[i]=from[i]=-1;
       for(int j:out[i])rows[i].add(j);
       for(int j:in[i])cols[i].add(j);
    }
    locked=seen=0;
 }
 double debt(const Block&x,int a,int b){
    I64 s=0;
    if(a==n)s=0;
    else if(b==n+1)s=potential.total-x.o;
    else if(!inner||charged)return x.debt;
    else{
       I64 l=0,h=potential.total-x.o;
       for(int k=0;k<8&&l<h;k++){
          I64 t=(l+h)/2;
          if(potential.F(t+x.o).first-potential.F(t).first>x.p)l=t+1;else h=t;
       }
       s=(l+h)/2;
       auto [y0,w0]=potential.F(s);auto [y1,w1]=potential.F(s+x.o);
       double slope=x.p+y0-y1;
       return max(x.debt,x.p*double(s)+x.q+w0-w1+slope*((slope<0?h:l)-s));
    }
    double w=x.p*double(s)+x.q+potential.F(s).second-potential.F(s+x.o).second;
    if(charged){
        if(joint){
           int pos=a==n?0:n-x.count;
           w-=prefixPrice[pos+x.count]-prefixPrice[pos];
           if(a<n)w+=.5*(rho[a]+sigma[pos]);
           if(b<n)w+=.5*(rho[b]+sigma[pos+x.count-1]);
        }
        w-=x.prepaid;
        if(a<n)w-=.5*unit(a,s);
        if(b<n)w-=.5*unit(b,s+x.o-job[b].tok);
    }
    return max(x.debt,w);
 }
 struct Choice{int row,col;};
 Choice pending[2*Max+1];
 int count;
 bool lock(int i,int j,double&margin){
    if(to[i]>=0||from[j]>=0)return to[i]==j;
    int k=j==n?n+1:j,a=first[i],b=last[k];
    auto&x=frag[a];const auto&y=frag[k];
    if(a==k||(x.anc&y.items).any())return false;
    int lo=max(x.lo,y.lo-x.count),hi=min(x.hi,y.hi-x.count);
    if(lo>hi)return false;
    if(a==n&&(y.anc&~(x.items|y.items)).any())return false;
    if(b==n+1&&(x.des&~(x.items|y.items)).any())return false;
    int edits=inverse.size();if(!force(i,j,margin))return false;
    stack[locked++]={i,j,a,b,x,edits};
    x.items|=y.items;x.anc|=y.anc;x.des|=y.des;
    x.lo=lo;x.hi=hi;x.count+=y.count;
    x.q+=y.q+x.o*y.p;x.o+=y.o;x.p+=y.p;
    x.prepaid+=y.prepaid+reserve[i][j];x.debt+=y.debt;double d=debt(x,a,b);margin-=rate*(d-x.debt);x.debt=d;
    first[b]=a;last[a]=b;to[i]=j;from[j]=i;
#ifdef CHECK_NETWORK
    if(dynamic)verifyAP();
#endif
    bool ok=noPrune||margin>=threshold-1e-5;
    for(int u:out[i])if(from[u]<0){
       auto&z=cols[u];z.del(i);
       if(z.count==0)ok=false;
       else if(z.count==1)pending[count++]={z.other,u};
    }
    for(int v:in[j])if(to[v]<0){
       auto&z=rows[v];z.del(j);
       if(z.count==0)ok=false;
       else if(z.count==1)pending[count++]={v,z.other};
    }
    ++steps;
    return ok;
 }
 void restore(int before){
    while(locked>before){
       auto&z=stack[--locked];int i=z.i,j=z.j,k=j==n?n+1:j;
       for(int u:out[i])if(from[u]<0)cols[u].add(i);
       for(int v:in[j])if(to[v]<0)rows[v].add(j);
       rollback(z.changes);to[i]=from[j]=-1;first[z.b]=k;last[z.a]=i;frag[z.a]=z.old;
    }
 }
 void explore(double margin){
    if(++seen>nodeLimit||((seen&1023)==0&&sec()>=until)){seen=nodeLimit;return;}
    ++calls;
    for(int h=0;h<count;h++){
       auto [i,j]=pending[h];if(!lock(i,j,margin))return;
    }
    if(locked==n+1){
       Seq q;int x=n;for(int i=0;i<n;i++){x=to[x];assert(x<n);q.push_back(x);}
       assert(to[x]==n);auto a=eval(q);assert(a.bill<INF);
       auto e=eval(anchor);double actual=a.arcs.gain-e.arcs.gain-H*(a.arcs.risk-e.arcs.risk)/500000.-rate*(a.bill-e.bill);
       assert(abs(actual-margin)<1.e-4);
       maximumScalar=max(maximumScalar,actual);
       double value=points(a);++leaves;
       if(value>bestScore+1e-10){best=q;bestScore=value;wins++;}
       return;
    }
    if(defects){
       // Close pending deviations first. Otherwise choose a fresh component.
       int i=-1;
       for(int t=locked-1;t>=0;t--){
          int r=rev[stack[t].j];if(to[r]<0){i=r;break;}
       }
       int d=locked;
       if(i<0){
          if(locked){
             int x=n;Seq q;q.reserve(n);
             for(int t=0;t<n;t++){
                x=to[x]>=0?to[x]:orig[x];if(x==n)break;
                q.push_back(x);
             }
             if(int(q.size())==n){
                auto a=eval(q);++completed;double v=points(a);
                if(v>bestScore+1e-10){best=q;bestScore=v;wins++;}
             }
          }
          for(int a=0;a<=n;a++)if(to[order[a]]<0){i=order[a];break;}
          assert(i>=0);
          pending[0]={i,orig[i]};count=1;
          explore(margin);restore(d);
          if(seen>=nodeLimit)return;
       }
       for(int pass=0;pass<2;pass++){
          for(int y:out[i])if(y!=orig[i]&&from[y]<0&&int(to[rev[y]]<0)==pass){
             if(!noPrune&&reduced(i,y)>margin-threshold+1e-5)continue;
             pending[0]={i,y};count=1;
             explore(margin);restore(d);if(seen>=nodeLimit)return;
          }
       }
       return;
    }
    int i=last[n];assert(i<=n&&to[i]==-1);
    if(orderBranch&&rows[i].count>2){
       for(int t=0;t<=n;t++)if(to[t]<0&&rows[t].count<rows[i].count){i=t;if(rows[i].count==2)break;}
    }
    int depth=locked;
    for(int y:out[i])if(from[y]<0){
       if(!noPrune&&reduced(i,y)>margin-threshold+1e-5)continue;
       pending[0]={i,y};count=1;
       explore(margin);restore(depth);
       if(seen>=nodeLimit)return;
    }
 }
 void search(double stop){
    until=stop;assign();initialize();count=0;
    for(int i=0;i<=n;i++){
       if(rows[i].count==1)pending[count++]={i,rows[i].other};
       if(cols[i].count==1)pending[count++]={cols[i].other,i};
    }
    ++solves;
#ifdef CHECK_NETWORK
    verifyAP();
#endif
    explore(upper);restore(0);
 }
};
}
