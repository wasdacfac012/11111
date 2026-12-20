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
struct Piece {
    int a,b,length,l,h,dt;
    L phi,o,f;
    Mask tasks,before;
} item[Max];
int keep,policy;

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
    auto &h=item[u];return h.phi+2*h.f*x+c.Z0(x,ceil)-c.Z0(x+h.dt,!ceil);
}
L actual(int i,int j,int x,int nx,L pi){
    return G[i][j]-c.charge(pi+phi(j,nx,0));
}
void dfs(int depth,int rank,int last,int x,L room,L minbill){
    if(room<=0||minbill>capB)return;
    if(used++>=nodecap){stopped=true;return;}
    if((++calls&255)==0&&sec()>limit){stopped=true;return;}
    const int m=k-depth+1;
    State&s=states[depth];State&t=states[depth+1];int*al=s.alive;
    auto*D=dist[depth];auto*P=par[depth];auto*branches=work[depth];
    int cnt=0,nx=x+(last==k?0:item[last].dt);
    L pi=phi(last,x,0);
    if(depth==k){
        L v=actual(last,k,x,nx,pi);
        L drop=W[last][k]-v;
        if(drop>=room)return;
        leaves++;Seq z=cur;
        int at=loc; for(int i=0;i<k;i++){auto &a=item[cand[i]];for(int j=a.a;j<a.b;j++)z[at++]=cur[j];}
        auto e=eval(z);
        if(e.bill<=capB&&val(e)>val(bestsol)+1e-18L){bestsol=e;best=z;hits++;}
        return;
    }
    // Early cutoff before shortest paths. Row choices and exact current time.
    int urgent=-1;
    for(int h=0;h<m;h++){
        int u=al[h];D[u]=inf;
        if(u!=last&&item[u].h<=rank){
            if(urgent!=-1||item[u].h<rank)return;urgent=u;
        }
    }
    for(int z=0;z<m;z++){
        int h=al[z],j=s.mt[h];
        if(j==k||W[last][j]==-inf||(urgent!=-1&&j!=urgent)||item[j].l>rank||(pred[j]&active).any())continue;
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
        dfs(depth+1,rank+item[j].length,j,nx,room-z.drop,bill);
        active.set(j);
    }
}
L threshold(int i,int j,int x,int end){
    auto &u=item[i],&v=item[j];
    if(flat)return 0;
    if(i==k)return c.charge(phi(j,x,0));
    if(j==k)return c.charge(phi(i,end-u.dt,0));
    Edge e{};e.d=u.dt+v.dt;e.b=2*(u.f+v.f);e.a=u.phi+v.phi+2LL*u.dt*v.f;
    int l=x,r=end-e.d;
    while(l<r){int m=(l+r)/2;if(e.positive(m))r=m;else l=m+1;}
    return c.charge(e.val(l));
}
vector<int> gather(int l,int r){
    vector<int> cuts;
    if(keep>=r-l){for(int x=l;x<=r;x++)cuts.push_back(x);return cuts;}
    vector<pair<L,int>> opts;
    int m=r-l;
    Match ap(m+1);
    for(int i=0;i<=m;i++)for(int j=0;j<=m;j++){
        int a=i==m?(l?cur[l-1]:n):cur[l+i], b=j==m?(r<n?cur[r]:n):cur[l+j];
        if(i==j)continue;
        if(i<m&&j<m){
            if(preds[a][b]||(succs[a]&preds[b]).any()||max(Lo[a]+1,Lo[b])>min(Hi[a]+1,Hi[b]))continue;
        }else if(i==m){
            if(Lo[b]>l||Hi[b]<l)continue;
        }else if(Lo[a]>=r||Hi[a]<r-1)continue;
        L g=upward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk;
        if(!flat){
            Edge e{};e.i=i==m?n:a;e.j=j==m?n:b;e.lo=i==m?tc[l]:j==m?tc[r]-d[a]:tc[l];e.hi=i==m?tc[l]:j==m?tc[r]-d[a]:tc[r]-d[a]-d[b];e.price();
            g-=c.charge(e.val(e.m));
        }
        ap.w[i][j]=g;
    }
    ap.solve();
    for(int i=1;i<m;i++){
        int a=cur[l+i-1],b=cur[l+i];
        L real=upward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk;
        if(!flat){
            Edge e{};e.i=a;e.j=b;e.lo=e.hi=tc[l+i-1];e.price();real=e.top;
        }
        L val=real+ap.u[i-1]+ap.v[i];
        L out=inf,in=inf;
        for(int z=0;z<=m;z++){
            if(z!=i&&ap.w[i-1][z]!=-inf)out=min(out,-ap.w[i-1][z]-ap.u[i-1]-ap.v[z]);
            if(z!=i-1&&ap.w[z][i]!=-inf)in=min(in,-ap.w[z][i]-ap.u[z]-ap.v[i]);
        }
        if(policy==0)val+=max(out,in);
        if(policy==1)val+=out+in;
        if(policy==2)val=real;
        opts.push_back({val,l+i});
    }
    sort(opts.begin(),opts.end());
    cuts={l,r};for(int z=0;z<keep-1;z++)cuts.push_back(opts[z].second);
    sort(cuts.begin(),cuts.end());return cuts;
}
void solve(int l,int r){
    auto cuts=gather(l,r);for(auto x:cuts)cerr<<x<<" ";cerr<<"\n";
    k=cuts.size()-1;loc=l;N=k+1;roots++;
    int Lout=l?cur[l-1]:n,Rout=r<n?cur[r]:n;
    L minbill=seed.bill;int x=tc[l],end=tc[r];
    active.reset();
    item[k]={};
    for(int i=0;i<k;i++){
        pred[i].reset();active.set(i);
        auto &h=item[i];h={};h.a=cuts[i];h.b=cuts[i+1];h.length=h.b-h.a;h.l=l;h.h=r-h.length;
        for(int j=h.a;j<h.b;j++){
            int a=cur[j];
            h.l=max(h.l,Lo[a]-(j-h.a));h.h=min(h.h,Hi[a]-(j-h.a));
            h.phi+=c.A[a]+2LL*c.P[a]*h.dt;
            h.o+=job[a].tok;h.f+=job[a].fee;h.dt+=d[a];
            h.tasks.set(a);h.before|=preds[a];
        }
    }
    Match ap(N);inc=0;
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)if(i!=j&&(item[i].before&item[j].tasks).any())pred[i].set(j);
    for(int i=k-1;i>=0;i--){
        for(int j=0;j<i;j++)if(pred[i][j])item[j].h=min(item[j].h,item[i].h-item[j].length);
    }
    for(int i=0;i<k;i++)
        for(int j=0;j<i;j++)if(pred[i][j])item[i].l=max(item[i].l,item[j].l+item[j].length);
    for(int i=0;i<=k;i++)for(int j=0;j<=k;j++){
        auto &u=item[i],&v=item[j];
        int a=i==k?Lout:cur[u.b-1],b=j==k?Rout:cur[v.a];W[i][j]=Wcol[j][i]=-inf;
        if(i==j)continue;
        if(i<k&&j<k){
            L delta=u.o*v.f-v.o*u.f;
            MinReg[i][j]=max<L>(0,delta);if(i<j)minbill-=MinReg[i][j];
            if(pred[i][j]||max(u.l+u.length,v.l)>min(u.h+u.length,v.h))continue;
        }else if(i==k){if(v.l>l)continue;}
        else if(u.h+u.length<r)continue;
        L g=G[i][j]=upward(Z(T)*arc[a][b].gain,H)-20000LL*arc[a][b].risk;
        ap.w[i][j]=Wcol[j][i]=W[i][j]=g-threshold(i,j,x,end);
    }
    for(int q=0;q<=k;q++){
        int i=q?q-1:k,j=q<k?q:k;
        int a=i==k?Lout:cur[item[i].b-1],b=j==k?Rout:cur[item[j].a];
        int xx=tc[cuts[q]],yy=i==k?xx:xx-item[i].dt;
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
    dfs(0,l,k,x,margin,minbill);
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
    setup();int stride=max(1,len/6);
    int only=argc>6?stoi(argv[6]):-1;
    keep=argc>7?stoi(argv[7]):58;policy=argc>8?stoi(argv[8]):0;
    if(keep<2)return 2;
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
