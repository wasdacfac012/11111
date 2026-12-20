#define SELFTEST
#include "../../dual/orbit/orbit.cpp"
using namespace orbit;
using LL=long long;
using II=__int128_t;
const LL NEG=-10000000000000000LL;
struct Parent { Seq seq,nx;Cost v; };
struct Log {
 LL tests=0,ones=0,prec=0,window=0,budget=0,better=0;
 LD best=-1;
 void write()const{
    cout<<','<<tests<<','<<ones<<','<<prec<<','<<window<<','<<budget<<','<<better<<','<<best;
 }
};
struct Pick{int r,s,flip;LL acc;};
struct Part{
 LL count=0,possible=0,maxW=NEG;
 Log top,all;
 vector<Pick> blocks;
} a0,a1,inside,crossed;
struct Heads{
 int n=0,good=0,col[Max],best=-1;
 LL value=NEG;
};
Parent p,q;
int sig[Max],pred[Max],orb[Max],bit[Max],k;
LL W[Max][Max],leg[Max][Max],delta[Max],root,upperBase,minBill,H;
int active;
LD topval;
Seq ans;
int rank0[Max],nx0[Max];
LL minPair(int x,int y){
 LL a=job[x].tok*job[y].fee,b=job[y].tok*job[x].fee;
 if(preds[y][x]||Hi[x]<Lo[y])return a;
 if(preds[x][y]||Hi[y]<Lo[x])return b;
 return min(a,b);
}
LL weight(int x,int y){
 if(x==y)return NEG;
 if(x==n)return Lo[y]==0?0:NEG;
 if(y==n)return Hi[x]==n-1?0:NEG;
 if(preds[x][y]||(succs[x]&preds[y]).any()||Hi[y]<Lo[x]+1||Lo[y]>Hi[x]+1)return NEG;
 LL d=job[x].tok*job[y].fee-minPair(x,y);
 return 500000LL*arc[x][y].gain-H*arc[x][y].risk-LL(II(H)*500000*d/capB);
}
void prepare(){
 int inv[Max];k=0;H=Q+p.v.gain;
 minBill=fixedBill;
 for(int i=0;i<n;i++)for(int j=0;j<i;j++)minBill+=minPair(i,j);
 for(int i=0;i<=n;i++)inv[p.nx[i]]=i;
 for(int i=0;i<=n;i++){
   pred[sig[i]=inv[q.nx[i]]]=i;
   for(int j=0;j<=n;j++)W[i][j]=weight(i,p.nx[j]);
   root+=W[i][i];
 }
 fill_n(orb,n+1,-1);
 for(int i=0;i<=n;i++)if(orb[i]<0){
    int m=0;LL t=0;
    for(int u=i;orb[u]<0;u=sig[u]){
       orb[u]=i;bit[u]=(sig[u]==u)?0:1<<k;
       ++m;t+=W[u][sig[u]]-W[u][u];
    }
    if(m>1){if(k>=24)exit(11);if(t>0)active|=1<<k;++k;}
    delta[i]=max(0LL,t);upperBase+=delta[i];
 }
 for(int r=0;r<=n;r++){
    LL total=0;
    for(int c=pred[r];c!=r;c=pred[c]){
        total+=W[c][sig[c]]-W[c][c];leg[r][c]=total;
    }
 }
 upperBase+=root;
}
void evaluate(Log&z,int mask,int r=-1,int c=-1,int s=-1,int d=-1,int flip=0){
 ++z.tests;
 for(int i=0;i<=n;i++)nx0[i]=(mask&bit[i])?q.nx[i]:p.nx[i];
 if(r>=0){
    for(int u=c;u!=r;u=sig[u])nx0[u]=q.nx[u];
    nx0[r]=p.nx[flip?d:c];
 }
 if(s>=0){
    for(int u=d;u!=s;u=sig[u])nx0[u]=q.nx[u];
    nx0[s]=p.nx[flip?c:d];
 }
 int t=n,len=0,x[Max];
 while((t=nx0[t])!=n){assert(len<n);rank0[t]=len;x[len++]=t;}
 if(len<n)return;
 ++z.ones;
 if(edges)for(int u=0;u<n;u++)for(int v:pre[u])if(rank0[u]<=rank0[v])return;
 ++z.prec;
 for(int i=0;i<n;i++)if(rank0[i]<Lo[i]||rank0[i]>Hi[i])return;
 ++z.window;
 Cost v{fixedBill,0,0};LL tokens=0;
 for(int i=0;i<n;i++){
    int u=x[i];v.bill+=tokens*job[u].fee;tokens+=job[u].tok;
    if(i)v=v+orbit::link(x[i-1],u);
 }
 if(v.bill>capB)return;
 ++z.budget;LD a=v.value();z.best=max(z.best,a);
 if(a>p.v.value()+1.e-13L)++z.better;
 if(a>topval){topval=a;ans.assign(x,x+n);}
}
Heads heads(int r,int s,int from){
 Heads z;
 int c=r;
 do{
    if(c!=from&&c!=sig[from]){
       z.col[z.n++]=c;
       if(W[from][c]>NEG){
          LL v=leg[r][c]+W[from][c]-W[from][from];++z.good;
          if(v>z.value){z.value=v;z.best=c;}
       }
    }
    c=pred[c];
 }while(c!=r&&c!=s);
 return z;
}
void first(){
 int f=(1<<k)-1;
 a0.count=a0.possible=1<<k;a0.maxW=upperBase;
 for(int m=0;m<=f;m++)evaluate(a0.all,m);
 for(int r=0;r<=n;r++){
    auto z=heads(r,-1,r);int g=f&~bit[r];
    LL many=1LL<<__builtin_popcount(g);
    a1.count+=z.n*many;a1.possible+=z.good*many;
    if(z.good){
       a1.maxW=max(a1.maxW,upperBase-delta[orb[r]]+z.value);
       evaluate(a1.top,active&g,r,z.best);
    }
    for(int i=0;i<z.n;i++){
       int c=z.col[i];int m=g;
       while(true){
         evaluate(a1.all,m,r,c);
         if(!m)break;m=(m-1)&g;
       }
    }
 }
 assert(a1.count==a1.all.tests);
}
void second(){
 int f=(1<<k)-1;
 for(int r=0;r<=n;r++)for(int s=0;s<r;s++){
    bool same=orb[r]==orb[s];
    int g=f&~(bit[r]|bit[s]);
    LL many=1LL<<__builtin_popcount(g);
    for(int b=0;b<2;b++){
       bool crossing=!same&&b;
       Part&z=crossing?crossed:inside;
       auto u=heads(r,s,b?s:r),v=heads(s,r,b?r:s);
       if(!u.n||!v.n)continue;
       z.count+=many*u.n*v.n;z.possible+=many*u.good*v.good;
       z.blocks.push_back({r,s,b,z.count});
       if(!u.good||!v.good)continue;
       LL w=upperBase-delta[orb[r]]-(same?0:delta[orb[s]])+u.value+v.value;
       z.maxW=max(z.maxW,w);
       evaluate(z.top,active&g,r,u.best,s,v.best,b);
    }
 }
}
void audit(Part&z,mt19937_64&rng){
 constexpr int limit=20000;
 LL it=min(LL(limit),z.count);
 for(LL i=0;i<it;i++){
    LL choice=z.count==it?i:uniform_int_distribution<LL>(0,z.count-1)(rng);
    auto p=lower_bound(z.blocks.begin(),z.blocks.end(),choice+1,[](const Pick&x,LL y){return x.acc<y;});
    if(p!=z.blocks.begin())choice-=(p-1)->acc;
    int r=p->r,s=p->s,b=p->flip;
    auto u=heads(r,s,b?s:r),v=heads(s,r,b?r:s);
    int c=u.col[choice%u.n];choice/=u.n;
    int d=v.col[choice%v.n];choice/=v.n;
    int mask=0;
    for(int h=((1<<k)-1)&~(bit[r]|bit[s]);h;h&=h-1){
       if(choice&1)mask|=h&-h;
       choice>>=1;
    }
    assert(!choice);
    evaluate(z.all,mask,r,c,s,d,b);
 }
}
void show(const char*name,const Part&z){
 LL baseline=p.v.gain*500000-H*p.v.risk;
 LD logbound=LD(z.maxW-baseline)/(500000.L*H)+LD(p.v.bill-minBill)/capB;
 cout<<name<<','<<n<<','<<k<<','<<z.count<<','<<z.possible<<','<<p.v.value()<<','<<(z.possible?p.v.value()*expl(logbound):0)<<','<<z.maxW<<','<<baseline<<','<<minBill<<','<<p.v.bill<<','<<H<<','<<capB;
 z.all.write();z.top.write();cout<<'\n';
}
int main(int argc,char**argv){
 if(argc!=3)return 1;
 AstraTextReader reader;if(!reader.load()||!reader.finish())return 3;
 ifstream fin(argv[1]);vector<Parent> all;
 while(true){
   Seq x(n);if(!(fin>>x[0]))break;for(int i=1;i<n;++i)if(!(fin>>x[i]))return 4;
   for(int&i:x)--i;
   auto y=read_cost(x);if(y.bill>capB)return 5;
   Seq nx(n+1,n);nx[n]=x[0];
   for(int i=1;i<n;++i)nx[x[i-1]]=x[i];
   all.push_back({x,nx,y});
 }
 sort(all.begin(),all.end(),[](const auto&a,const auto&b){return a.v.value()>b.v.value();});
 if(all.size()<2)return 6;
 p=all[0];q=all[1];ans=p.seq;topval=p.v.value();
 prepare();first();second();
 mt19937_64 rng(75493013);audit(inside,rng);audit(crossed,rng);
 cout<<setprecision(15);
 show("0",a0);show("1",a1);show("2_inside",inside);show("2_cross",crossed);
 ofstream out(argv[2]);for(auto v:ans)out<<v+1<<' ';out<<'\n';
}
