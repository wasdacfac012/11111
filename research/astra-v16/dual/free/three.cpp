// Smith clock, nonbacktracking walk relaxation. Reader, Cost primitives
// and exact::exponential from the user's AstraJoint.cpp.
#include <bits/stdc++.h>
using namespace std;
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline const auto start=Clock::now();
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
struct Link {
 int gain=0,risk=0;
 Link operator+(Link b)const{return {gain+b.gain,risk+b.risk};}
 Link operator-(Link b)const{return {gain-b.gain,risk-b.risk};}
};
struct Load {
 I64 tok=0,fee=0;
 Load operator+(Load b)const{return {tok+b.tok,fee+b.fee};}
 Load operator-(Load b)const{return {tok-b.tok,fee-b.fee};}
};
inline I64 flip(Load a,Load b){return b.tok*a.fee-a.tok*b.fee;}
inline int n,Q,Lo[Max],Hi[Max],edges;
inline I64 capB,fixedBill;
inline double invB;
inline Link arc[Max][Max];
inline Load job[Max];
inline Seq pre[Max],post[Max],topo;
inline bitset<Max> preds[Max],succs[Max];
inline bool flat=true,freeRun=true;

struct Sol {
 I64 bill=INF;
 Link arcs;
};
inline Sol eval(const Seq&p) {
 if(int(p.size())!=n)return {};
 bitset<Max> seen;
 Sol a{fixedBill,{}};
 I64 tokens=0;
 int prior=n;
 for(int i=0;i<n;i++) {
    int u=p[i];
    if(u<0||u>=n||seen.test(u)||i<Lo[u]||i>Hi[u]||(preds[u]&~seen).any())return {};
    a.bill+=tokens*job[u].fee;tokens+=job[u].tok;
    a.arcs=a.arcs+arc[prior][u];prior=u;seen.set(u);
 }
 return a;
}
// Task data have nonnegative fixed point fields with at most 3 decimal places.
struct AstraTextReader {
 unsigned char buf[65536];
 size_t cursor=0,available=0;
 int get(){
    if(cursor==available){
        available=fread(buf,1,sizeof(buf),stdin);cursor=0;
        if(!available)return EOF;
    }
    return buf[cursor++];
 }
 static bool space(int c){return c==' ' || (c>=9&&c<=13);}
 static bool digit(int c){return c>='0'&&c<='9';}
 int first(){
    int c=get();while(space(c))c=get();
    return c;
 }
 // Call only after the last expected token.
 bool finish(){return first()==EOF && !ferror(stdin);}
 // Parse a complete whitespace-delimited field. Check the bound BEFORE each
 // multiply, and narrow only after validating the exact (scaled) value.
 template<class T>
 bool number(T& out,I64 lo,I64 hi,bool scaled=false,bool orderId=false){
    int c=first();
    const I64 cap=scaled?hi/1000:hi;
    I64 value=0;
    int remaining=10;
    bool seen=false;
    while(digit(c)){
        if(orderId&&remaining--==0)return false;
        int d=c-'0';
        if(value>cap/10||(value==cap/10&&d>cap%10))return false;
        value=value*10+d;seen=true;c=get();
    }
    if(scaled){
        value*=1000;
        if(c=='.'){
            int factor=100;
            for(c=get();digit(c);c=get()){
                if(!factor)return false;
                value+=factor*(c-'0');factor/=10;seen=true;
            }
        }
    }
    if(!seen||(!space(c)&&c!=EOF)||value<lo||value>hi)return false;
    out=static_cast<T>(value);
    return true;
 }
 bool load(){
    I64 initial;
    if(!number(n,1,Max-1)||!number(initial,1,200000)||
       !number(capB,1,1000000000000000LL))return false;
    invB=1./capB;
    for(int u=0;u<n;u++){
        int quality;
        I64 outputPrice;
        if(!number(quality,0,100000,true)||!number(job[u].tok,0,50000)||
           !number(job[u].fee,1,10000)||!number(outputPrice,1,10000))return false;
        Q+=quality;
        fixedBill+=job[u].fee*initial+job[u].tok*outputPrice;
        flat&=flip(job[u],job[0])==0;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].gain,0,100000,true))return false;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].risk,0,1000,true))return false;
    }
    if(!number(edges,0,5000))return false;
    freeRun=edges==0;
    for(int i=0;i<edges;++i){
       int x,y;
       if(!number(x,1,n)||!number(y,1,n)||x==y)return false;
       --x;--y;
       if(preds[y].test(x))return false;
       preds[y].set(x);
       pre[y].push_back(x);post[x].push_back(y);
    }
    int deg[Max];
    for(int u=0;u<n;u++){
       if(!number(Lo[u],1,n)||!number(Hi[u],Lo[u],n))return false;
       --Lo[u];--Hi[u];
       freeRun&=Lo[u]==0&&Hi[u]==n-1;
       deg[u]=pre[u].size();if(!deg[u])topo.push_back(u);
    }
    for(int i=0;i<n;i++){
       if(i>=int(topo.size()))return false;
       int u=topo[i];
       Lo[u]=max(Lo[u],int(preds[u].count()));
       for(int v:post[u]){
         preds[v]|=preds[u];preds[v].set(u);Lo[v]=max(Lo[v],Lo[u]+1);
         if(!--deg[v])topo.push_back(v);
       }
    }
    for(auto it=topo.rbegin();it!=topo.rend();++it){
       int u=*it;Hi[u]=min(Hi[u],n-1-int(succs[u].count()));
       if(Lo[u]>Hi[u])return false;
       for(int v:pre[u]){succs[v]|=succs[u];succs[v].set(u);Hi[v]=min(Hi[v],Hi[u]-1);}
    }
    return true;
 }
};
}


namespace routing {
using Z=__int128_t;using L=long long;using VD=vector<double>;using VL=vector<L>;
constexpr L T=10000000000LL, M=1000000,inf=1LL<<58;
constexpr double Scale=10000000.; // 1 unit is 1e-3 log points
L downward(Z n,L b){Z v=n/b-(n%b<0);if(v<=-inf||v>=inf)throw overflow_error("coefficient");return L(v);}
L upward(Z n,L b){return -downward(-n,b);}
struct Cost{
 int X[Max],Y[Max],P[Max],O[Max],anchor[Max];
 L A[Max],area[Max],C;
 int alpha,beta;
 L mu;int H,k,step,tot;
 vector<int> which;
 vector<L> coef;
 int locate(int s)const{int q=which[s>>8];while(q+1<n&&X[q+1]<=s)++q;return q;}
 L dZ(int s,L&den)const{
   int q=locate(s),z=s-X[q];den=X[q+1]-X[q];return 2LL*Y[q]*den+(2LL*z+1)*(Y[q+1]-Y[q]);
 }
 L Z0(int s,bool ceil)const{
   int q=locate(s),z=s-X[q],h=X[q+1]-X[q],p=Y[q+1]-Y[q];return area[q]+2LL*Y[q]*z+(1LL*p*z*z+(ceil?h-1:0))/h;
 }
 L charge(L m)const{return downward(Z(T/M)*mu*m,4*capB);}
 L credit(int i,int r)const{return upward(Z(T/M)*mu*coef[i]*r,capB);}
 L arcBenefit(int i,int j)const{return upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;}
 void build(int a,int b,L mul,int h,int nb){
   alpha=a;beta=b;mu=mul;H=h;k=nb;
   vector<int> id(n);iota(id.begin(),id.end(),0);coef.resize(n);
   for(int i:id){P[i]=job[i].fee+b;O[i]=job[i].tok+a;assert(P[i]>0&&O[i]>0);coef[i]=a*job[i].fee-b*job[i].tok;}
   P[n]=O[n]=anchor[n]=0;A[n]=0;
   sort(id.begin(),id.end(),[&](int i,int j){return 1LL*O[i]*P[j]<1LL*O[j]*P[i];});
   X[0]=Y[0]=0;area[0]=0;C=fixedBill-1LL*a*b*n*(n-1)/2;
   for(int j=0;j<n;j++){
      int i=id[j];anchor[i]=X[j];X[j+1]=X[j]+O[i];Y[j+1]=Y[j]+P[i];
      area[j+1]=area[j]+L(O[i])*(Y[j]+Y[j+1]);
      A[i]=area[j+1]-area[j]-2LL*P[i]*X[j];
      C+=1LL*P[i]*X[j]-job[i].tok*b*(n-1);
   }
   tot=X[n];step=tot/k+1;
   int idx=0;
   for(int s=0;s<=tot;s+=256){while(idx+1<n&&X[idx+1]<=s)idx++;which.push_back(idx);}
 }
 int bin(int s)const{return s/step;}
} c;
namespace exact {
using I=__int128_t;
constexpr I64 Scale=T;
constexpr I64 Perfect = 100*Scale;

void ensure(bool b,const char* reason){
    if(!b)throw runtime_error(reason);
}
string show(I64 x){
    string tail=to_string(x%Scale);
    return to_string(x/Scale)+"."+string(10-tail.size(),'0')+tail;
}
I up(I a,I b){return (a+b-1)/b;} // nonnegative a, strictly positive b

struct Interval{I64 lo=0,hi=Perfect;};
Interval exponential(I64 z,I64 normal,I a,I b){
    ensure(z>0&&z<=normal&&b>0,"bad exponent input");
    if(a<=-64*b)return {0,1};  // 100*10^10*exp(-64)<1
    if(a>=32*b)return {0,Perfect};
    constexpr I P=I(1)<<59;
    // Get floor(P*|a|/(128*b)) by long division. Avoid a wide product.
    bool neg=a<0;I rem=neg?-a:a,den=128*b;
    I y=0;
    for(int t=0;t<59;t++){rem*=2;y*=2;if(rem>=den){rem-=den;++y;}}
    I yh=y+(rem!=0),low=P,high=P,tl=P,th=P;
    for(int k=1;k<=24;k++){
        tl=tl*y/(P*k);th=up(th*yh,P*k);
        if(neg&&(k&1)){low-=th;high-=tl;}
        else{low+=tl;high+=th;}
    }
    // |tail| <= 2*(1/2)^25/25! < 1/P.
    --low;++high;
    ensure(low>0&&high<2*P,"bad Taylor enclosure");
    int shift=0;
    for(int i=0;i<7;i++){
        low=low*low/P;high=up(high*high,P);
        shift*=2;
        while(high>2*P){low/=2;high=up(high,2);++shift;}
        if(shift>=32)return {0,Perfect};
    }
    I bottom=P*normal;
    I numLo=(low*z)<<shift,numHi=(high*z)<<shift;
    // Even in the upper bound case bottom*Perfect<5.8e37, within int128.
    I64 l=numLo>=bottom?Perfect:I64(numLo*Perfect/bottom);
    I64 h=numHi>=bottom?Perfect:I64(up(numHi*Perfect,bottom));
    return {l,h};
}

I64 ub(L H,L val){
    return exponential(H,Q+100000LL*(n-1),I(T)*(Q-H)+I(H)*val,I(T)*H).hi;
}
}
struct Walk{
 int K,step,H;
 int jump[Max],num[Max];
 bool rev=false;
 vector<L> pen;

 L earn[Max][Max];


 int id(int t,int i){return t*n+i;}
 void init(int unit,int width,int h){
   H=h;step=unit;K=c.tot/unit;
   if(*min_element(c.O,c.O+n)<step||1LL*(K+1)*n>1280000)throw logic_error("grid");
   pen.resize(n*(K+1));
   for(int i=0;i<n;++i){
      jump[i]=c.O[i]/unit;num[i]=(c.O[i]%unit!=0);

      for(int j=0;j<n;++j)if(i!=j){
          earn[i][j]=rev?c.arcBenefit(j,i):c.arcBenefit(i,j);
          guard(earn[i][j]);
      }
      for(int t=0;t<=K;++t){
        int lo=t*step,hi=min(lo+step-1,c.tot-c.O[i]);
        if(lo>hi){pen[id(t,i)]=inf;continue;}
        if(rev){int end=c.tot-c.O[i];int tmp=end-hi;hi=end-lo;lo=tmp;}
        int x=clamp(c.anchor[i],lo,hi);
        L f=c.A[i]+2LL*c.P[i]*x+c.Z0(x,0)-c.Z0(x+c.O[i],1);
        pen[id(t,i)]=downward(Z(T)*f,2*capB);
        guard(pen[id(t,i)]);
      }
   }
 }

 struct Pair{
    L best=-inf,next=-inf;
    int pick=-1;
 };
 struct State{
    Pair row[5];int key[4],count=0;
    const Pair& get(int k)const{
       for(int e=0;e<count;++e)if(key[e]==k)return row[e+1];
       return row[0];
    }
    L value(int a,int b)const{
       auto&r=get(a);return r.pick==b?r.next:r.best;
    }
 };
 vector<State> table;
 long long nodes=0,leaves=0,limit=3000000;
 L goal;
 bool done=true;
 VL prices;
 int deepest=0;
 bitset<Max> seen;
 long long dominated=0;
 void guard(L term){if(term < -inf/(8*(K+n+1)) || term>inf/(8*(K+n+1)))throw overflow_error("coefficient");}
 struct First{uint16_t next[9];};
 vector<First> sparse;
 // Sort the nine best suffix bounds lazily. Falling through keeps all arcs.
 First& list(int last,int t){
   auto &a=sparse[id(t,last)];
   if(a.next[0])return a;
   auto p=table.data()+n*t;
   int sz=0;
   L best[9];
   for(int j=0;j<n;++j)if(j!=last){
      L val=earn[last][j]+p[j].get(last).best;
      if(sz==9&&val<=best[8])continue;
      int k=sz=min(sz+1,9);--k;
      while(k&&val>best[k-1]){
         a.next[k]=a.next[k-1];best[k]=best[k-1];--k;
      }
      best[k]=val;a.next[k]=j+1;
   }
   return a;
 }
 Seq path;
 Sol ref;
 bool proof=false;
 long long exceeded=0;
 L branch(int last,int prev,int x,int cnt,L val){
   if(cnt==n){
      ++leaves;
      if(proof){
         auto u=eval(path);
         if(u.bill<=capB){
            Z excess=Z(500000)*capB*(u.arcs.gain-ref.arcs.gain)-Z(H)*(Z(500000)*(u.bill-ref.bill)+Z(capB)*(u.arcs.risk-ref.arcs.risk));
            if(excess>0){
               if(!exceeded){cout<<"tangent_counterexample";for(int j:path)cout<<" "<<j+1;cout<<endl;}
               ++exceeded;
            }
         }
      }
      return val;
   }
   if(!done)return inf;
   if(++nodes%50000000==0)cerr<<nodes<<" "<<leaves<<" "<<deepest<<" "<<sec()<<endl;
   if(nodes>limit){done=false;return inf;}
   deepest=max(cnt,deepest);
   State* p=table.data()+(x/step)*n;
   L best=-inf;
   const auto *a=last<n&&n>=11?list(last,x/step).next:nullptr;
   auto tried=seen;
   for(int it=0;it<(a?9:n);++it){
      int j=a?int(a[it])-1:it;
      if(!a&&tried[j])continue;
      L score=val+(last==n?0:earn[last][j]);
      auto &sel=p[j].get(last);L b=sel.best;
      if(a&&score+b<=goal)return max(best,score+b);
      if(a&&it==8){a=nullptr;it=-1;continue;}
      if(a&&seen[j])continue;
      tried.set(j);
      if(prev<n&&sel.pick==prev)b=sel.next;
      if(b==-inf)throw logic_error("prefix");
      if(score+b<=goal){best=max(best,score+b);continue;}
      int y=x+c.O[j]; int z1=rev?c.tot-y:x;
      L f=c.A[j]+2LL*c.P[j]*z1+c.Z0(z1,0)-c.Z0(z1+c.O[j],1);
      L z=score-prices[j]-downward(Z(T)*f,2*capB);
      path[rev?n-cnt-1:cnt]=j;
      seen.set(j);L child=branch(j,last,y,cnt+1,z);seen.reset(j);

      if(!done)return inf;
      best=max(best,child);
   }
   return best;
 }

 L verify(const VL&price){
   table.resize(n*(K+1));
   L value[Max],alt[Max];int after[Max];int ids[Max];
   for(int t=K;t>=0;--t)for(int i=0;i<n;++i){
      auto&r=table[id(t,i)];
      if(pen[id(t,i)]==inf)continue;
      int l=t+jump[i],u=l+num[i];
      int count=0;
      if(u>=K&&l<=K){
        ids[count++]=n;value[n]=alt[n]=0;after[n]=-1;
      }
      if(l<K)for(int j=0;j<n;++j)if(i!=j){
         auto&x=table[id(l,j)].get(i);
         auto&y=table[id(u<K?u:l,j)].get(i);
         auto&a=(x.best>=y.best?x:y);
         if(a.best==-inf)continue;
         L z=max(x.pick==a.pick?x.next:x.best,y.pick==a.pick?y.next:y.best);
         ids[count++]=j;value[j]=a.best+earn[i][j];
         after[j]=a.pick;
         alt[j]=(z==-inf?-inf:z+earn[i][j]);
      }
      auto offer=[&](int k,Pair&v){
         int second=-1;
         for(int h=0;h<count;++h){
           int j=ids[h];if(j==k)continue;
           L b=(k==after[j]?alt[j]:value[j]);
           if(b>v.best){second=v.pick;v.next=v.best;v.best=b;v.pick=j;}
           else if(b>v.next){second=j;v.next=b;}
         }
         if(v.best!=-inf)v.best-=pen[id(t,i)]+price[i];
         if(v.next!=-inf)v.next-=pen[id(t,i)]+price[i];
         return second;
      };
      int b=offer(n+1,r.row[0]);
      // Only the top two choices and their respective successors can
      // change the top two under an exclusion one step farther back.
      auto add=[&](int k){
         if(k<0||k>=n)return;
         for(int d=0;d<r.count;++d)if(r.key[d]==k)return;
         r.key[r.count]=k;
         offer(k,r.row[++r.count]);
      };
      for(int j:{r.row[0].pick,b})if(j>=0){add(j);add(after[j]);}
   }
   L top=-inf;
   for(int i=0;i<n;++i)top=max(top,table[i].row[0].best);
   return top+accumulate(price.begin(),price.end(),0LL)-downward(Z(T)*c.C,capB);
 }

};
}
int main(int argc,char**argv)try{
 using namespace routing;
 AstraTextReader rd; if(!rd.load()||!rd.finish()||n<2||argc<6||n>500)return 2;
 Seq p(n);ifstream in(argv[1]);for(int&u:p){if(!(in>>u))return 3;--u;}
 Sol v=eval(p);if(v.bill>capB)return 4;
 int H=Q+v.arcs.gain;if(!H)return 5;
 int unit=stoi(argv[2]);
 int width=n-1;
 if(unit<=0)return 6;
 L correction=0,prior=0;
 for(int i=0;i<n;++i){job[i].tok+=4*job[i].fee;correction+=4*prior*job[i].fee;prior+=job[i].fee;}
 c.build(0,0,M,H,1);c.C-=correction;
 for(int i=0;i<n;++i)job[i].tok-=4*job[i].fee;
 auto w=make_unique<Walk>();w->rev=argc>6&&stoi(argv[6]);w->init(unit,width,H);
 VD x(n,0);VL price(n),best;L b=inf;
 if(argc>5&&string(argv[5])!="-"){
    ifstream f(argv[5]);for(int i=0;i<n;++i){if(!(f>>price[i]))return 7;x[i]=price[i]/Scale;w->guard(price[i]);}
 }
 cout<<setprecision(12);
 w->prices=price;w->proof=string(argv[3])=="prove";w->ref=v;w->path.resize(n);
 L target=downward(Z(T)*v.arcs.gain,H)-20000LL*v.arcs.risk-upward(Z(T)*v.bill,capB);
 w->goal=w->proof?target:stoll(argv[3]);w->limit=stoll(argv[4]);
 cout<<"target "<<target<<" H "<<H<<" Q "<<Q<<" risk "<<v.arcs.risk<<" bill "<<v.bill<<" cap "<<capB<<" step "<<unit<<" reverse "<<w->rev<<endl;

 L base=w->verify(price);cout<<"base "<<base<<" "<<exact::show(exact::ub(H,base))<<" "<<sec()<<endl;
 w->sparse.resize(n*(w->K+1));
 L ans=w->branch(n,n,0,0,accumulate(price.begin(),price.end(),0LL)-downward(Z(T)*c.C,capB));
 cout<<"out "<<ans<<" "<<(w->done?exact::show(exact::ub(H,ans)):"FAIL")<<" "<<w->nodes<<" "<<w->leaves<<" "<<w->deepest<<" "<<w->dominated<<" "<<sec()<<endl;
 if(w->done&&w->proof){
    cout<<"tangent_excess_count "<<w->exceeded<<endl;
    if(!w->exceeded){
       auto z=exact::exponential(H,Q+100000LL*(n-1),-Z(v.bill)*500000-Z(capB)*v.arcs.risk,Z(capB)*500000);
       cout<<"GLOBAL_OPTIMUM "<<exact::show(z.lo)<<" "<<exact::show(z.hi)<<endl;
    }
 }
 return !w->done;
}catch(const exception&e){cerr<<"no certificate "<<e.what()<<'\n';return 9;}
