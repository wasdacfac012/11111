#pragma once
namespace forked {
using namespace routing;
using U=uint64_t;
constexpr int D=60,K=D+2;
constexpr double NEG=-1e80;
struct Subsequence {
 int m;
 int item[K],task[K],maxNext[K],lo[K],hi[K];
 double P[K][K],Q[K][K],jump[K][K],w[K][K],charge[K],take[K],omit[K];
 signed char prev[K][K];
 bool valid[K];
 void setup(int nItems,const Seq&order,const Seq&jobs,int outside,int offset,int direction,
            double gain[Max][Max]){
   m=nItems;task[0]=outside;item[0]=m;
   for(int j=1;j<=m;j++){
     item[j]=order[j-1];int x=task[j]=jobs[item[j]];
     lo[j]=direction==1?Lo[x]-offset+1:offset-Hi[x];
     hi[j]=direction==1?Hi[x]-offset+1:offset-Lo[x];
     for(int i=0;i<j;i++){
       int y=task[i];w[i][j]=direction==1?gain[y][x]:gain[x][y];
     }
   }
 }
 // Internal path DP in either direction. A transition skips only optional tasks.
 void prefix(const double*price,U yes,U no){
   int last=m+1;
   for(int i=m;i>=0;i--){
     maxNext[i]=last;valid[i]=!(no>>item[i]&1);
     if(yes>>item[i]&1)last=i;
     charge[i]=price[item[i]];
     fill_n(P[i],m+1,NEG);fill_n(Q[i],m+1,NEG);fill_n(jump[i],m+2,NEG);
   }
   P[0][0]=0;
   for(int j=1;j<=m;j++)if(valid[j]){
     for(int i=0;i<j;i++)if(valid[i]&&maxNext[i]>=j){
        int a=max(0,lo[j]-1),b=min(i,hi[j]-1);double z=w[i][j]+charge[j];
        for(int c=a;c<=b;c++)if(P[i][c]+z>P[j][c+1]){
           P[j][c+1]=P[i][c]+z;prev[j][c+1]=i;
        }
     }
   }
 }
 U decode(int j,int c)const{
   U mask=0;
   while(j>0){mask|=U(1)<<item[j];j=prev[j][c--];}
   return mask;
 }
 // Q starts with the opposite subsequence's terminal score plus the seam.
 void backward(){
   for(int i=m;i>=0;i--)if(valid[i]){
     for(int j=i+1;j<=min(m,maxNext[i]);j++)if(valid[j]){
       int a=max(0,lo[j]-1),b=min(i,hi[j]-1);double z=w[i][j]+charge[j];
       double h=NEG;
       for(int c=a;c<=b;c++){
          double p=z+Q[j][c+1];Q[i][c]=max(Q[i][c],p);h=max(h,P[i][c]+p);
       }
       jump[i][j]=h;
     }
     double h=NEG;
     for(int c=0;c<=i;c++)h=max(h,P[i][c]+Q[i][c]);
     take[item[i]]=h;
   }else take[item[i]]=NEG;
   // The maximal path skipping j crosses one unique jump (a,b), a<j<b.
   for(int i=1;i<m;i++)jump[i][m+1]=max(jump[i][m+1],jump[i-1][m+1]);
   for(int i=0;i<m;i++)for(int j=m;j>i;j--){
     jump[i][j]=max(jump[i][j],jump[i][j+1]);
     if(i>0)jump[i][j]=max(jump[i][j],jump[i-1][j]);
   }
   for(int j=1;j<=m;j++)omit[item[j]]=jump[j-1][j+1];
 }
};
struct Solver{
 Subsequence left,right;
 int m,l,r;
 double gain[Max][Max],H,mu,rate,baseline,R0,current,initial,bestScore,bestScalar,until;
 double pairVal[K][K],linear[K],rowL[K],rowR[K],alpha[K][K],pi[K],nu[K][K],constant;
 U all,prior[K],after[K],leftPicked,rightPicked;
 Seq p,answer,jobs,ri;
 int rounds=0,nodes=0,visits=0,consistent=0,improved=0,maxsteps=100;
 long long DPs=0;
 double points(const Sol&a)const{
   if(a.bill>capB)return -1;
   return 100.*max(n==1?1:0,Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.arcs.risk/500000.-a.bill*invB);
 }
 void reset(Seq a,double multiplier=1){
   p=answer=a;auto v=eval(a);H=max(1,Q+v.arcs.gain);mu=multiplier;rate=H*invB*mu;
   bestScore=points(v);bestScalar=0;
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)gain[i][j]=arc[i][j].gain-H*arc[i][j].risk/500000.;
 }
 void setup(int lo,int hi,const Seq&other){
    l=lo;r=hi;m=r-l;all=(U(1)<<m)-1;
    assert(m>=2&&m<=D);
    int index[Max],rank[K];fill_n(index,n,-1);
    jobs.assign(p.begin()+l,p.begin()+r);Seq li(m);iota(li.begin(),li.end(),0);
    int a=l?p[l-1]:n,b=r==n?n:p[r];baseline=0;
    I64 tokens=0;
    for(int t=0;t<m;t++){
       int x=jobs[t];index[x]=t;
       baseline+=gain[t?jobs[t-1]:a][x]-rate*(tokens*job[x].fee);
       tokens+=job[x].tok;
    }
    baseline+=gain[jobs.back()][b];
    ri.clear();tokens=0;R0=0;
    for(int x:other)if(index[x]>=0){
       rank[index[x]]=ri.size();ri.push_back(index[x]);
       R0-=rate*(tokens*job[x].fee);tokens+=job[x].tok;
    }
    reverse(ri.begin(),ri.end());
    assert(ri.size()==size_t(m));
    left.setup(m,li,jobs,a,l,1,gain);right.setup(m,ri,jobs,b,r,-1,gain);
    fill_n(linear,m+1,0);fill_n(prior,m,0);fill_n(after,m,0);fill_n(pi,m+1,0);
    for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
       int x=jobs[i],y=jobs[j];
       double v=rate*(job[x].tok*job[y].fee-job[x].fee*job[y].tok);
       if(rank[i]>rank[j]){linear[i]-=v;pairVal[i][j]=0;}
       else pairVal[i][j]=v;
       alpha[i][j]=v>0?.5:0;nu[i][j]=0;
       if(preds[y][x])prior[j]|=U(1)<<i,after[i]|=U(1)<<j;
    }
    visits=0;
 }
 double dual(U mustL,U mustR){
    ++DPs;
    constant=R0-baseline;
    for(int i=0;i<=m;i++)rowL[i]=linear[i]+pi[i],rowR[i]=pi[i],constant-=pi[i];
    for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
       double v=pairVal[i][j],a=alpha[i][j],price=nu[i][j];
       rowL[i]+=price;rowL[j]-=price;
       if(v>=0){
          constant+=v*(1-a);rowL[i]-=v*(1-a);rowL[j]+=v*a;
       }else rowL[i]-=v*a,rowL[j]+=v*a;
    }
    left.prefix(rowL,mustL,mustR);right.prefix(rowR,mustR,mustL);
    double z=NEG;int x=-1,y=-1,s=-1;
    for(int i=0;i<=m;i++)if(left.valid[i]&&left.maxNext[i]>m){
       for(int j=m-i;j<=m;j++)if(right.valid[j]&&right.maxNext[j]>m){
          int u=left.task[i],v=right.task[j];
          if(u==v&&u!=n)continue;
          if(u!=n&&v!=n&&(preds[u][v]||(succs[u]&preds[v]).any()))continue;
          double edge=gain[u][v];
          for(int c=m-j;c<=i;c++){
             double a=left.P[i][c],b=right.P[j][m-c];
             if(a<NEG/2||b<NEG/2)continue;
             double w=a+b+edge;
             if(w>z)z=w,x=i,y=j,s=c;
             left.Q[i][c]=max(left.Q[i][c],b+edge);
             right.Q[j][m-c]=max(right.Q[j][m-c],a+edge);
             left.jump[i][m+1]=max(left.jump[i][m+1],w);
             right.jump[j][m+1]=max(right.jump[j][m+1],w);
          }
       }
    }
    if(x<0)return NEG;
    leftPicked=left.decode(x,s);rightPicked=right.decode(y,m-s);
    left.backward();right.backward();
    return current=z+constant;
 }
 Seq materialize(U a)const{
    Seq q=p;int t=l;
    for(int i=0;i<m;i++)if(a>>i&1)q[t++]=jobs[i];
    for(auto it=ri.rbegin();it!=ri.rend();it++)if(!(a>>*it&1))q[t++]=jobs[*it];
    assert(t==r);return q;
 }
 double score(U a){
    auto q=materialize(a);auto v=eval(q);
    if(v.bill==INF)return NEG;
    auto old=eval(p);
    double d=v.arcs.gain-old.arcs.gain-H*(v.arcs.risk-old.arcs.risk)/500000.-rate*(v.bill-old.bill);
    bestScalar=max(bestScalar,d);
    double z=points(v);
    if(z>bestScore+1e-10){answer=q;bestScore=z;improved++;}
    return d;
 }
 void repair(U x){
    U a=x,b=x;
    for(int i=0;i<m;i++){
       if(x>>i&1)a|=prior[i];else b&=~after[i];
    }
    score(a);if(a!=b)score(b);
 }
 double step(U closed){
    double discrepancy=0;
    for(int i=0;i<m;i++)if(!(closed>>i&1)){
       double x=left.take[i]-left.omit[i],y=right.take[i]-right.omit[i];
       double delta=clamp(-.175*(x+y),-80000.,80000.);
       pi[i]+=delta;discrepancy=max(discrepancy,abs(delta));
    }
    for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
       int a=(leftPicked>>i)&1,b=(leftPicked>>j)&1;
       if(prior[j]>>i&1)nu[i][j]=max(0.,nu[i][j]+4000.*(b-a));
       if(pairVal[i][j]>=0)alpha[i][j]=clamp(alpha[i][j]+.22*(1-a-b),0.,1.);
       else alpha[i][j]=clamp(alpha[i][j]+.22*(b-a),0.,1.);
    }
    return discrepancy;
 }
 void branch(U mustL,U mustR,int depth=0){
    if(mustL&mustR||visits>=maxsteps||sec()>=until)return;
    ++nodes;
    int split=-1;U use=0,closed=mustL|mustR;
    int iters=closed==all?1:(depth==0?12:3);
    for(int rep=0;rep<iters;rep++){
       if(visits>=maxsteps||sec()>=until)return;
       visits++;
       double bound=dual(mustL,mustR);
       if(bound<bestScalar-1e-5)return;
       if(leftPicked+rightPicked==all&&(leftPicked&rightPicked)==0){
          consistent++;
          double real=score(leftPicked);
          if(real>bound-1e-5)return;
       }else{
          repair(leftPicked);repair(all^rightPicked);
       }
       if(closed==all)return;
       U ambiguous=(~(leftPicked^rightPicked))&all&~closed;
       U todo=ambiguous?ambiguous:(all&~closed);
       double worst=-1;
       for(U j=todo;j;j&=j-1){
          int i=__builtin_ctzll(j);
          double delta=abs(left.take[i]-left.omit[i])+abs(right.take[i]-right.omit[i]);
          if(delta>worst)worst=delta,split=i;
       }
       use=leftPicked;
       if(step(closed)<1.e-6&&rep>1)break;
    }
    if(split<0)return;
    U u=mustL|prior[split]|(U(1)<<split),v=mustR|after[split]|(U(1)<<split);
    if(use>>split&1){branch(u,mustR,depth+1);branch(mustL,v,depth+1);}
    else {branch(mustL,v,depth+1);branch(u,mustR,depth+1);}
 }
};
}
