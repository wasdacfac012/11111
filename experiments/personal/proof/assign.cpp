#include "../../standard/proof/shared.h"
constexpr I64 Unit=10000000;
I64 mass[Max],y[Max],splitWeight[Max],flow[Max],price[Max];
I64 leftMass[Max],leftY[Max],earliest[Max],tailMass[Max];
I64 sumT,sumF,total,mat[Max][Max];
Wide product;
Seq order;

// 行列对偶变量给出指派费用的下界，最后逐项检查全部不等式。
I64 assignment(){
 const int size=n+1;
 I64 row[Max+1]={},col[Max+1]={};
 int owner[Max+1]={},prior[Max+1];
 for(int i=1;i<=size;i++){
  owner[0]=i;
  I64 slack[Max+1];fill(slack,slack+size+1,Infinity);
  bool seen[Max+1]={};int j=0;
  do{
   seen[j]=true;
   int u=owner[j],next=0;
   I64 d=Infinity;
   for(int k=1;k<=size;k++)if(!seen[k]){
    I64 v=mat[u-1][k-1]-row[u]-col[k];
    if(v<slack[k])slack[k]=v,prior[k]=j;
    if(slack[k]<d)d=slack[k],next=k;
   }
   assert(next);
   for(int k=0;k<=size;k++)if(seen[k]){
    row[owner[k]]+=d;col[k]-=d;
   }else slack[k]-=d;
   j=next;
  }while(owner[j]);
  while(j){
   int p=prior[j];owner[j]=owner[p];j=p;
  }
 }
 I64 sum=0;
 for(int i=1;i<=size;i++){
  sum+=row[i]+col[i];
  for(int j=1;j<=size;j++)assert(row[i]+col[j]<=mat[i-1][j-1]);
 }
 return sum;
}

// 坐标按两倍质量存储，使任务的中心坐标也是整数。
I64 center(int u){return leftMass[u]*2+mass[u];}
int line(I64 x){
 int lo=0,hi=n;
 while(hi-lo>1){
  int m=(lo+hi)/2;
  if(2*leftMass[order[m]]<=x)lo=m;else hi=m;
 }
 return order[lo];
}
// 取凸函数的一条支撑直线，所有除法向下取整。
I64 portion(int i,int j,I64 x,bool outgoing){
 if(i==n)return 0;
 I64 fraction=outgoing?splitWeight[i]:Unit-splitWeight[i];
 I64 ordinate=2*(leftY[j]-leftY[i])+down(Wide(y[j])*(x-2*leftMass[j]),mass[j]);
 Wide value=Wide(mass[i])*ordinate-Wide(y[i])*(x-2*leftMass[i]);
 I64 charge=down(value*Scale,2*product*capB);
 I64 f=price[i]+(outgoing?2:-2)*flow[i];
 return down(Wide(charge)*fraction,Unit)+down(Wide(f)*(x-center(i)),4*total);
}
// 浮点运算只用于挑选支撑直线。任意一对支撑直线都有效。
long double gradient(int i,int j,bool outgoing){
 if(i==n)return 0;
 long double change=mass[i]*(long double)y[j]/mass[j]-y[i];
 auto frac=outgoing?splitWeight[i]:Unit-splitWeight[i];
 return change*frac/Unit*Scale/(long double)product/capB+
        (price[i]+(outgoing?2:-2)*flow[i])/(2.L*total);
}
I64 least(int i,int j,I64 a,I64 b){
 assert(0<=a&&a<=b&&b<=total);
 I64 l=a,r=b;
 for(int step=0;step<24&&l<r;step++){
  I64 m=l+(r-l)/2;
  int u=line(2*m-mass[i]),v=line(2*m+mass[j]);
  if(gradient(i,u,true)+gradient(j,v,false)<0)l=m+1;
  else r=m;
 }
 I64 middle=l+(r-l)/2;
 I64 span=max(1LL,total/1000000);
 auto interval=[&](I64 low,I64 high,I64 sample){
  int u=line(2*sample-mass[i]),v=line(2*sample+mass[j]);
  auto at=[&](I64 t){
   return portion(i,u,2*t-mass[i],true)+portion(j,v,2*t+mass[j],false);
  };
  return min(at(low),at(high));
 };
 if(a==b)return interval(a,b,a);
 I64 left=interval(a,middle,max(a,middle-span));
 I64 right=interval(middle,b,min(b,middle+span));
 return min(left,right);
}
int main(int argc,char**argv){
 assert(argc==3);
 ifstream cert(argv[1]);I64 gain;int count;
 cert>>gain>>count;assert(cert&&gain>0);
 parse(gain);assert(n==count);
 int factor=stoi(argv[2]);assert(factor>=1&&factor<=32);
 I64 B=capB;
 capB=(B+factor-1)/factor;
 I64 adjustment=-down(-Wide(Scale)*(B-capB),capB);
 for(int i=0;i<n;i++){
  cert>>splitWeight[i]>>flow[i];
  assert(cert&&0<=splitWeight[i]&&splitWeight[i]<=Unit);
  sumT+=job[i].tok;sumF+=job[i].fee;
 }
 product=Wide(sumT)*sumF;
 Wide base=Wide(fixedBill)*product;
 for(int i=0;i<n;i++){
  y[i]=sumF*job[i].tok;
  mass[i]=y[i]+sumT*job[i].fee;
  assert(mass[i]>0);
  for(int j=0;j<i;j++)base-=Wide(y[i])*y[j];
 }
 char type;int u,v;I64 amount;
 Wide gaps=0;
 while(cert>>type){
  cert>>u>>v>>amount;
  assert(cert&&0<=u&&u<n&&0<=v&&v<n&&amount>=0&&preds[v][u]);
  if(type=='T'){
   y[u]-=amount;y[v]+=amount;
   base+=Wide(amount)*mass[v];
  }else{
   assert(type=='L');
   price[u]+=amount;price[v]-=amount;
   I64 d=mass[u]+mass[v];
   for(int k=0;k<n;k++)if(preds[v][k]&&succs[u][k])d+=2*mass[k];
   gaps+=Wide(amount)*d;
  }
 }
 order=topo;
 sort(order.begin(),order.end(),[](int a,int b){
  return Wide(y[a])*mass[b]<Wide(y[b])*mass[a];
 });
 I64 prevY=0;
 for(int i:order){
  leftMass[i]=total;leftY[i]=prevY;
  base+=Wide(prevY)*mass[i];
  prevY+=y[i];total+=mass[i];
  gaps+=Wide(price[i])*center(i);
 }
 assert(Wide(total)==2*product);
 for(int i=0;i<n;i++){
  int left=Lo[i],right=n-1-Hi[i];
  Seq pool;
  for(int j=0;j<n;j++)if(j!=i){
   if(preds[i][j]||Hi[j]<=Lo[i]){earliest[i]+=mass[j];left--;}
   else if(succs[i][j]||Lo[j]>=Hi[i]){tailMass[i]+=mass[j];right--;}
   else pool.push_back(j);
  }
  sort(pool.begin(),pool.end(),[](int a,int b){return mass[a]<mass[b];});
  for(int j=0;j<left;j++)earliest[i]+=mass[pool.at(j)];
  for(int j=0;j<right;j++)tailMass[i]+=mass[pool.at(j)];
 }
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
  mat[i][j]=1000*Scale;
  if(i==j)continue;
  I64 a=0,b=total;
  if(i==n){
   if(Lo[j])continue;
   b=0;
  }else if(j==n){
   if(Hi[i]!=n-1)continue;
   a=total;
  }else{
   if(preds[i][j]||(succs[i]&preds[j]).any()||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j])continue;
   a=max(earliest[i]+mass[i],earliest[j]);
   b=total-max(tailMass[i],tailMass[j]+mass[j]);
   if(a>b)continue;
  }
  mat[i][j]=least(i,j,a,b)-edge[i][j];
 }
 I64 lower=down(base*Scale,product*capB)+down(gaps,2*total);
 report(adjustment-lower-assignment());
}
