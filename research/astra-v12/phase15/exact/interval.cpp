// Closed-interval Hamiltonian search, with exact conditional assignment loss
// and the *actual* cumulative-clock contribution on each fixed arc.
// The external witness is a development seed. All output must be rescored.
#define main old_calc_entry
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace tube {
using namespace routing;
using Mask=bitset<Max>;
int k,loc,N,H,d[Max],tc[Max]; L fee[Max],mu;
int id[Max],cand[Max]; Mask pred[Max];
Seq cur,best;Sol seed,bestsol;
L W[Max][Max],Wcol[Max][Max],G[Max][Max],inc,MinReg[Max][Max];
bool stopped=false;long long boxes=0,calls=0,leaves=0,hits=0,complete=0,positive=0,skips=0,roots=0;
double limit;int nodecap,used;
long double val(Sol z){if(z.bill>capB)return -1e100L;if(Q+z.arcs.gain==0)return -1e90L;return logl(Q+z.arcs.gain)-z.arcs.risk/500000.L-(long double)z.bill/capB;}
long double score(Sol z){return 100.L*(Q+z.arcs.gain)/(Q+100000.L*(n-1))*expl(-z.arcs.risk/500000.L-(long double)z.bill/capB);}
struct State {
    int mt[Max];
    L u[Max],v[Max];
    int alive[Max];
};
State states[Max+1];
struct Branch{
    int next;L drop;int by;
    bool operator<(const Branch&o)const{return drop<o.drop;}
};
Branch work[Max+1][Max];Mask active;
int par[Max+1][Max];
L dist[Max+1][Max];
L billpart;
L phi(int u,int x,bool ceil){
    if(flat||u==k)return 0;
    int i=id[u];
    return c.A[i]+2LL*c.P[i]*x+c.Z0(x,ceil)-c.Z0(x+d[i],!ceil);
}
L actual(int i,int j,int x,int nx,L pi){
    return G[i][j]-c.charge(pi+phi(j,nx,0));
}
void dfs(int depth,int last,int x,L room,L minbill){
    if(room<=0||minbill>capB)return;
    if(used++>=nodecap){stopped=true;return;}
    if((++calls&255)==0&&sec()>limit){stopped=true;return;}
    const int m=k-depth+1;
    State&s=states[depth];State&t=states[depth+1];int*al=s.alive;
    auto*D=dist[depth];auto*P=par[depth];auto*branches=work[depth];
    int cnt=0,nx=x+(last==k?0:d[id[last]]);
    L pi=phi(last,x,0);
    if(depth==k){
        L v=actual(last,k,x,nx,pi);
        L drop=W[last][k]-v;
        if(drop>=room)return;
        leaves++;Seq z=cur;
        for(int i=0;i<k;i++)z[loc+i]=id[cand[i]];
        auto e=eval(z);
        if(e.bill<=capB&&val(e)>val(bestsol)+1e-18L){bestsol=e;best=z;hits++;}
        return;
    }
    // Early cutoff before shortest paths. Row choices and exact current time.
    int urgent=-1;
    for(int h=0;h<m;h++){
        int u=al[h];D[u]=inf;
        if(u!=last&&Hi[id[u]]<=loc+depth){
            if(urgent!=-1||Hi[id[u]]<loc+depth)return;urgent=u;
        }
    }
    for(int z=0;z<m;z++){
        int h=al[z],j=s.mt[h];
        if(j==k||W[last][j]==-inf||(urgent!=-1&&j!=urgent)||Lo[id[j]]>loc+depth||(pred[j]&active).any())continue;
        L r=-W[last][j]-s.u[last]-s.v[j];
        if(r>=room)continue;
        L e=actual(last,j,x,nx,pi);
        r=-e-s.u[last]-s.v[j];
        if(r<room)branches[cnt++]={j,r,h};
    }
    if(!cnt)return;
    D[last]=0;int todo[Max];copy_n(al,m,todo);int num=m;
    // Reverse Dijkstra in the alternating assignment graph.
    while(num){
        int h=0;for(int a=1;a<num;a++)if(D[todo[a]]<D[todo[h]])h=a;
        int v=todo[h];if(D[v]==inf)break;
        todo[h]=todo[--num];int j=s.mt[v];L off=D[v]-s.v[j];
        for(int a=0;a<num;a++){
            int u=todo[a];L w=Wcol[j][u];if(w==-inf)continue;
            L alt=off-s.u[u]-w;
            if(alt<D[u]){D[u]=alt;P[u]=v;}
        }
    }
    int total=0;
    for(int a=0;a<cnt;a++){
        Branch z=branches[a];if(D[z.by]==inf)continue;
        z.drop+=D[z.by];if(z.drop<room)branches[total++]=z;
    }
    if(!total)return;
    L mx=0;
    for(int a=0;a<m;a++){int u=al[a];if(D[u]<inf)mx=max(mx,D[u]);}
    int h=0;
    for(int a=0;a<m;a++){
        int u=al[a];if(D[u]==inf)D[u]=mx;
        if(u!=last)t.alive[h++]=u;
        t.u[u]=s.u[u]+D[u];t.v[s.mt[u]]=s.v[s.mt[u]]-D[u];
    }
    sort(branches,branches+total);
    for(int a=0;a<total&&!stopped;a++){
        auto z=branches[a];int j=z.next;
        L bill=minbill;
        for(int b=0;b<m-1;b++){
            int u=t.alive[b];
            t.mt[u]=s.mt[u];bill+=MinReg[j][u];
        }
        if(bill>capB)continue;
        for(int u=z.by;u!=last;u=P[u])t.mt[u]=s.mt[P[u]];
        active.reset(j);cand[depth]=j;
        dfs(depth+1,j,nx,room-z.drop,bill);
        active.set(j);
    }
}
void solve(int l,int r){
    int m=r-l;k=m;loc=l;N=m+1;roots++;
    int Lout=l?cur[l-1]:n, Rout=r<n?cur[r]:n;
    L minbill=seed.bill;
    int x=tc[l],end=tc[r];
    active.reset();
    for(int i=0;i<k;i++){
        id[i]=cur[l+i];pred[i].reset();active.set(i);
    }
    id[k]=n;
    Match ap(N);inc=0;
    for(int i=0;i<=k;i++)for(int j=0;j<=k;j++){
        int a=i==k?Lout:id[i],b=j==k?Rout:id[j];W[i][j]=Wcol[j][i]=-inf;
        if(i==j)continue;
        if(i<k&&j<k){
            if(preds[a][b])pred[i].set(j);
            L v=job[a].tok*job[b].fee-job[b].tok*job[a].fee;
            MinReg[i][j]=max<L>(0,v);if(i<j)minbill-=MinReg[i][j];
            if(preds[a][b]||(succs[a]&preds[b]).any()||max(Lo[a]+1,Lo[b])>min(Hi[a]+1,Hi[b]))continue;
        }else if(i==k){
            if(Lo[b]>l||Hi[b]<l)continue;
        }else if(j==k){
            if(Lo[a]>=r||Hi[a]<r-1)continue;
        }
        L g=G[i][j]=upward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk;
        if(!flat){
            if(i==k)g-=c.charge(phi(j,x,0));
            else if(j==k)g-=c.charge(phi(i,end-d[a],0));
            else{
                Edge e{};e.i=a;e.j=b;e.lo=x;e.hi=end-d[a]-d[b];e.price();
                g=e.top;
            }
        }
        ap.w[i][j]=Wcol[j][i]=W[i][j]=g;
    }
    for(int q=0;q<=k;q++){
        int i=q?q-1:k,j=q<k?q:k;
        int a=i==k?Lout:id[i],b=j==k?Rout:id[j];
        int xx=tc[l+q],yy=i==k?xx:xx-d[a];
        L cst=phi(i,yy,1)+phi(j,xx,1);
        inc+=downward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk-upward(Z(T/M)*mu*cst,4*capB);
    }
    inc-=upward(Z(T/M)*(mu-M)*(capB-seed.bill),capB);
    ap.solve();L margin=ap.score-inc;if(margin<0)throw runtime_error("bad root");
    if(!margin){skips++;return;}
    for(int i=0;i<=k;i++){
        states[0].alive[i]=i;states[0].mt[i]=ap.mate[i];states[0].u[i]=ap.u[i];states[0].v[i]=ap.v[i];
    }
    used=0;stopped=false;long long leaves0=leaves;
    dfs(0,k,x,margin,minbill);
    boxes+=used;
    if(!stopped)complete++;
    if(leaves>leaves0+1)positive++;
}
void setup(){
    int ds=0;
    seed=eval(cur);H=Q+seed.arcs.gain;if(H<1)throw runtime_error("H=0");
    tc[0]=0;
    for(int i=0;i<n;i++){
        d[i]=job[i].tok+4*job[i].fee;job[i].tok=d[i];
    }
    c.which.clear();c.build(0,0,mu,H,1);
    for(int i=0;i<n;i++){
        tc[i+1]=tc[i]+d[cur[i]];job[i].tok-=4*job[i].fee;
    }
}
int main1(int argc,char**argv){
    AstraTextReader read;if(!read.load()||!read.finish()||argc<2)return 2;
    ifstream file(argv[1]);cur.resize(n);
    for(int &a:cur){if(!(file>>a))return 2;--a;}
    seed=bestsol=eval(cur);if(seed.bill>capB)return 2;best=cur;
    int len=argc>2?stoi(argv[2]):50;
    nodecap=argc>3?stoi(argv[3]):30000;
    limit=argc>4?stod(argv[4]):3.5;
    mu=argc>5?stoll(argv[5]):M;
    if(mu<M||mu>M*100||nodecap<=0)return 2;
    if(len>n)len=n;
    if(len<2)return 3;
    auto before=score(seed);
    setup();int stride=max(1,len/4);
    int only=argc>6?stoi(argv[6]):-1;
    for(int s=0;s<=n-len&&sec()<limit;){
        int l=only<0?s:only;
        if(l<0||l+len>n)return 2;
        solve(l,l+len);
        if(cur!=best){cur=best;setup();}
        if(s==n-len||only>=0)break;s=min(n-len,s+stride);
    }
    for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');
    rusage ru{};getrusage(RUSAGE_SELF,&ru);
    cerr<<setprecision(16)<<"{\"n\":"<<n<<",\"k\":"<<len<<",\"initial\":"<<before<<",\"best\":"<<score(bestsol)<<",\"gain\":"<<score(bestsol)-before<<",\"roots\":"<<roots<<",\"complete\":"<<complete<<",\"skip\":"<<skips<<",\"positive\":"<<positive<<",\"nodes\":"<<calls<<",\"leaves\":"<<leaves<<",\"hits\":"<<hits<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<"}\n";
    return 0;
}
}
int main(int n,char**v){try{return tube::main1(n,v);}catch(exception&e){cerr<<e.what()<<"\n";return 2;}}
