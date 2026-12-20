// Tiny, self-contained packet scheduling experiment. Four two-task blocks.
#include <bits/stdc++.h>
using namespace std;
using L=long long;using Z=__int128_t;
constexpr int M=4,N=3*M-1,U=1<<N,D=500000;
int o[N],p[N],pre[N],g[N+1][N],r[N+1][N],lo[N],hi[N],H;
L B,sums[U];
struct Label{
 L fee=0;int gain=0,risk=0;
 bool dominates(Label t)const{return fee<=t.fee&&gain>=t.gain&&risk<=t.risk;}
 auto key()const{return tie(fee,gain,risk);}
};
using Set=vector<Label>;
void keep(Set&a,Label t){
 for(auto&x:a)if(x.dominates(t))return;
 a.erase(remove_if(a.begin(),a.end(),[&](Label v){return t.dominates(v);}),a.end());a.push_back(t);
}
bool same(Set a,Set b){
 if(a.size()!=b.size())return false;
 auto cmp=[](auto x,auto y){return x.key()<y.key();};
 sort(a.begin(),a.end(),cmp);sort(b.begin(),b.end(),cmp);
 for(size_t i=0;i<a.size();i++)if(a[i].key()!=b[i].key())return false;
 return true;
}
Z value(Label v,L twice){
 return Z(2)*B*(L(D)*v.gain-L(H)*v.risk)-Z(D)*H*twice;
}
long double score(Label v){
 return (L(H)+v.gain)*expl(-1.L*v.fee/B-1.L*v.risk/D);
}
struct Move{int source,mask,need;L b;Label local;};
vector<Move> options[M];
void prepare(){
 for(int s=1;s<U;s++)sums[s]=sums[s&(s-1)]+o[__builtin_ctz(s)];
 for(int j=0;j<M;j++){
    options[j].clear();
    for(int x=0;x<N;x++)if(x%3<2)for(int a=0;a<2;a++){
       if(x/3==j&&(a||x%3))continue;
       int v[3]={3*j+1-a,x,3*j+2},n=2+(j+1<M);
       for(int h=0;h<2;h++,swap(v[0],v[1])){
          Move m{};m.source=x/3;
          for(int i=0;i<n;i++)m.mask|=1<<v[i];
          int seen=0,last=j?3*j-1:N;bool ok=true;
          for(int i=0;i<n;i++){
             int y=v[i],t=3*j+i;
             if((pre[y]&m.mask&~seen)||t<lo[y]||t>hi[y])ok=false;
             m.need|=pre[y]&~m.mask;
             m.local.fee+=sums[seen]*p[y];m.b+=p[y];seen|=1<<y;
             m.local.gain+=g[last][y];m.local.risk+=r[last][y];last=y;
          }
          if(ok)options[j].push_back(m);
       }
    }
 }
}
long long labels[3],states[3],steps[3];
Set solve(int cap){
 map<int,Set> front,next;front[0].push_back({});
 for(int j=0;j<M;j++){
    next.clear();
    for(auto&[mask,vs]:front){
       labels[cap]+=vs.size();states[cap]++;
       for(auto&m:options[j]){
          if((mask&m.mask)||(m.need&~mask))continue;
          if(m.source>j&&(mask&(3<<(3*m.source))))continue;
          int s=mask|m.mask;
          if(__builtin_popcount(unsigned(s)>>(3*j+3))>cap)continue;
          for(auto t:vs){
             steps[cap]++;
             t.fee+=sums[mask]*m.b+m.local.fee;t.gain+=m.local.gain;t.risk+=m.local.risk;
             if(t.fee<=B)keep(next[s],t);
          }
       }
    }
    front.swap(next);
 }
 return front.at(U-1);
}
struct Stats{long long all=0,local=0,valid=0,legal=0,under=0,over=0,badpre=0,wrongfee=0,badbudget=0,cap1=0,cap0=0;
 int trials=0;
 void show()const{
    cout<<trials<<" "<<all<<" "<<local<<" "<<valid<<" "<<legal<<" "<<under<<" "<<over<<" "<<badpre<<" "<<wrongfee<<" "<<badbudget<<" "<<cap1<<" "<<cap0<<"\n";
 }
} stat;
void oracle(){
 Set front[3];Z best=-(Z(1)<<105);
 Z price=best,bad=best,screen=best,proxyReal=best;
 bool wrong=false,illegal=false;
 long double realBest=-1;
 array<int,M> src;iota(src.begin(),src.end(),0);
 do{
    for(int out=0;out<1<<M;out++){
       bool duplicate=false;for(int j=0;j<M;j++)if(src[j]==j&&(out>>j&1))duplicate=true;
       if(duplicate)continue;
       int req=0;L approx=0,oldO=0,oldP=0;
       int perm[N];
       for(int j=0;j<M;j++){
         int a=3*j+(out>>j&1),x=3*src[j]+(out>>src[j]&1);
         perm[3*j]=3*j+1-(out>>j&1);perm[3*j+1]=x;
         if(j+1<M)perm[3*j+2]=3*j+2;
         int count=0;for(int k=0;k<=j;k++)count+=src[k]>j;req=max(req,count);
         L dO=o[x]-o[a],dP=p[x]-p[a];
         approx+=oldO*dP-oldP*dO;oldO+=dO;oldP+=dP;
       }
       for(int rev=0;rev<1<<M;rev++){
          stat.all++;
          int seen=0,last=N;L tok=0;Label t;bool internal=true,global=true;
          for(int i=0;i<N;i++){
             int j=i/3,h=i%3,x=perm[i+((h<2&&(rev>>j&1))?1-2*h:0)];
             int room=(1<<perm[3*j])|(1<<perm[3*j+1]);
             if(j+1<M)room|=1<<(3*j+2);
             if((pre[x]&room&~seen)||lo[x]>i||hi[x]<i)internal=false;
             if(pre[x]&~seen)global=false;
             seen|=1<<x;t.fee+=tok*p[x];tok+=o[x];t.gain+=g[last][x];t.risk+=r[last][x];last=x;
          }
          assert(seen==U-1);if(!internal)continue;stat.local++;
          Z trueV=value(t,2*t.fee);
          L guess=2*t.fee-approx;Z proxy=value(t,guess);
          if(t.fee<=B&&trueV>bad){bad=trueV;wrong=!global;}
          if(!global)continue;stat.valid++;
          if(guess<=2*B&&t.fee>B)stat.under++;
          if(guess>2*B&&t.fee<=B)stat.over++;
          if(guess<=2*B&&proxy>screen)screen=proxy,illegal=t.fee>B;
          if(t.fee>B)continue;
          stat.legal++;if(proxy>price)price=proxy,proxyReal=trueV;
          best=max(best,trueV);realBest=max(realBest,score(t));
          for(int k=req;k<=2;k++)keep(front[k],t);
       }
    }
 }while(next_permutation(src.begin(),src.end()));
 stat.badpre+=wrong;stat.wrongfee+=proxyReal<best;stat.badbudget+=illegal;stat.trials++;
 for(int k=0;k<=2;k++){
    auto actual=solve(k);assert(same(actual,front[k]));
    long double z=-1;for(auto&t:actual)z=max(z,score(t));
    if(k==1)stat.cap1+=z>=realBest;
    if(k==0)stat.cap0+=z>=realBest;
 }
}
int main(){
 mt19937 gen(746203);
 cout<<"cases all local precedence_ok feasible false_accept false_reject pre_winner_bad fee_winner_bad budget_winner_bad exact_at_1 exact_at_0\n";
 for(int cls=0;cls<3;cls++){
   stat={};
   for(int test=0;test<120;test++){
      L base=0,tok=0;H=550000+gen()%200000;
      for(int i=0;i<N;i++){
         p[i]=1+gen()%10000;o[i]=cls==0?4*p[i]:gen()%50001;
         pre[i]=0;for(int j=0;j<i;j++)if((gen()%16)<2)pre[i]|=1<<j;
         hi[i]=test%2?i+gen()%(N-i):N-1;lo[i]=test%2?gen()%(i+1):0;
         for(int j=0;j<N;j++)g[i][j]=gen()%100001,r[i][j]=gen()%1001;
         base+=tok*p[i];tok+=o[i];
      }
      B=base+(cls==2?base/1000:base/5);
      prepare();oracle();
   }
   stat.show();
 }
 for(int i=0;i<3;i++)cout<<"width "<<i<<" states "<<states[i]<<" labels "<<labels[i]<<" steps "<<steps[i]<<"\n";
}
