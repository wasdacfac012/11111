// Integer cuts on a reduced-cost assignment. Single threaded. No submission I/O.
#include <bits/stdc++.h>
using namespace std;
using I=long long;
constexpr I INF=1LL<<59;
constexpr int M=501;
using Mask=bitset<M>;
using Vec=vector<I>;
using Matrix=vector<Vec>;
struct Cut {
    Mask left, right;
    int demand;
};
struct Graph {
    int n; // dummy n, total n+1
    vector<Mask> pre,post;
    vector<int> topo;
    Matrix initial;
    vector<int> lo,hi;
    explicit Graph(int n):n(n),pre(n+1),post(n+1),initial(n+1,Vec(n+1,INF)),lo(n),hi(n,n-1){}
    void setup() {
        for(int v=0;v<n;++v)for(int i=0;i<n;++i)if(pre[i][v])pre[i]|=pre[v];
        for(int i=0;i<n;++i) {
            if(pre[i][i])throw runtime_error("cycle in DAG");
            topo.push_back(i);
            for(int j=0;j<n;++j)if(pre[i][j])post[j].set(i);
        }
        sort(topo.begin(),topo.end(),[&](int i,int j){return pair{pre[i].count(),i}<pair{pre[j].count(),j};});
    }
    Cut build(Mask S,bool strengthened) const {
        Mask T;for(int i=0;i<=n;++i)if(!S[i])T.set(i);
        if(!strengthened)return {S,T,1};
        // Terminal dummy lies after every real task. It is outside S.
        int best=0,a=-1,b=-1;
        vector<int> d(n+1),first(n+1,-1),last(n+1,-1);
        for(int ix=0;ix<=n;++ix) {
            int j=ix==n?n:topo[ix];
            for(int k=0;k<ix;++k) {
                int i=topo[k];
                if(j!=n&&!pre[j][i])continue;
                int cross=S[i]&&!S[j];
                if(d[j]<d[i]+cross){
                    d[j]=d[i]+cross;
                    first[j]=d[i]?first[i]:i;
                    last[j]=cross?j:last[i];
                }
            }
            if(d[j]>best)best=d[j],a=first[j],b=last[j];
        }
        if(best<1||a<0||b<0)throw logic_error("empty cut");
        Mask forb=pre[a]|post[b];
        // If h is real, an arc to the end dummy cannot lie in [t,h].
        if(b!=n)forb.set(n);
        return {S&~forb,T&~forb,best};
    }
    // Hungarian shortest augmenting paths. All dual updates are integral.
    I minAssign(const Matrix& c,vector<int>& mate,Matrix* residual=nullptr) const {
        const int N=n+1;
        Vec u(N+1),v(N+1),d(N);
        vector<int> owner(N+1,-1),from(N);
        for(int i=0;i<N;++i){
            fill(d.begin(),d.end(),INF);
            bitset<M+1> seen;
            int j=N; owner[j]=i;
            do {
                int a=owner[j],b=-1; I gain=INF;
                seen.set(j);
                for(int l=0;l<N;++l)if(!seen[l]) {
                    if(c[a][l]!=INF) {
                        I z=c[a][l]-u[a]-v[l];
                        if(z<d[l])d[l]=z,from[l]=j;
                    }
                    if(d[l]<gain)gain=d[l],b=l;
                }
                if(b<0)throw runtime_error("no assignment");
                for(int l=0;l<=N;++l){
                    if(seen[l])u[owner[l]]+=gain,v[l]-=gain;
                    else if(l<N&&d[l]!=INF)d[l]-=gain;
                }
                j=b;
            }while(owner[j]!=-1);
            do {
                int k=from[j];owner[j]=owner[k];j=k;
            }while(j!=N);
        }
        mate.resize(N);
        I sum=0;
        for(int j=0;j<N;++j){
            int i=owner[j];mate[i]=j;
            if(c[i][j]==INF||c[i][j]!=u[i]+v[j])throw runtime_error("non-tight mate");
            sum+=c[i][j];
        }
        for(int i=0;i<N;++i)for(int j=0;j<N;++j)
            if(c[i][j]<u[i]+v[j])throw runtime_error("dual violation");
        if(residual) {
            *residual=c;
            for(int i=0;i<N;++i)for(int j=0;j<N;++j)
                if(c[i][j]!=INF)(*residual)[i][j]-=u[i]+v[j];
        }
        return sum;
    }
    struct Result {
        I value=0;int rounds=0,cuts=0,multi=0,maxK=0,pair=0,path=0;
    };
    vector<Mask> breakSets(const vector<int>& mate,Result& r) const {
        vector<Mask> sets;
        // Two disjoint arcs forcing each block before the other.
        for(int i=0;i<n;++i)if(mate[i]<n)for(int j=0;j<i;++j)if(mate[j]<n){
            int x=mate[i], y=mate[j];
            if(x==j||y==i)continue;
            auto pi=pre[i]|pre[x], pj=pre[j]|pre[y];
            int Li=max(lo[i],lo[x]-1),Ui=min(hi[i],hi[x]-1);
            int Lj=max(lo[j],lo[y]-1),Uj=min(hi[j],hi[y]-1);
            if((pi[j]||pi[y]||Li+2>Uj)&&(pj[i]||pj[x]||Lj+2>Ui)){
                Mask h;h.set(i).set(j);sets.push_back(h);++r.pair;
            }
        }
        // First inconsistent contiguous subpath from each real vertex.
        vector<Mask> after(n+1),before(n+1);
        for(int t=0;t<=n;++t)for(int i=0;i<n;++i) {
            if(lo[i]>=t)after[t].set(i);
            if(hi[i]<t)before[t].set(i);
        }
        for(int i=0;i<n;++i){
            Mask vertices,anc,desc;
            int l=0,u=n-1,len=0;
            for(int j=i;j!=n&&!vertices[j];j=mate[j]) {
                bool bad=bool((vertices&post[j]).any());
                l=max(l,lo[j]-len);u=min(u,hi[j]-len);
                ++len;vertices.set(j);anc|=pre[j];desc|=post[j];
                l=max(l,int((anc&~vertices).count()));
                u=min(u,n-len-int((desc&~vertices).count()));
                if(bad||l>u||(anc&desc&~vertices).any()||(after[u]&before[l+len]&~vertices).any()){
                    vertices.reset(j); // all outgoing arcs except the final vertex
                    if(vertices.none())throw logic_error("infeasible singleton");
                    sets.push_back(vertices);++r.path;break;
                }
            }
        }
        stable_sort(sets.begin(),sets.end(),[](const Mask& a,const Mask& b){return a.count()<b.count();});
        return sets;
    }
    Result lift(int mode,const vector<vector<int>>* witnesses=nullptr,I *audit=nullptr) const {
        Matrix c=initial;
        vector<int> mate;
        Result r;
        if(minAssign(c,mate)!=0)throw logic_error("input must be a reduced matrix");
        vector<int> owner(n+1);
        for(int i=0;i<=n;++i){
            owner[mate[i]]=i;
            if(c[i][mate[i]]!=0)throw logic_error("expected zero cost optimal assignment");
        }
        Mask seen;
        vector<Mask> parts;
        for(int i=0;i<=n;++i)if(!seen[i]){
            Mask s;
            for(int j=i;!seen[j];j=mate[j])s.set(j),seen.set(j);
            if(!s[n])parts.push_back(s);
        }
        auto price=[&](const Cut& f){
            ++r.cuts;r.maxK=max(r.maxK,f.demand);r.multi+=f.demand>1;
            if(witnesses)for(auto& p:*witnesses) {
                int active=0;
                for(int i=0;i<=n;++i)active+=f.left[i]&&f.right[p[i]]&&mate[i]!=p[i];
                if(active<f.demand)throw logic_error("false conflict");
                ++*audit;
            }
            if(f.left.none())throw logic_error("missing mandatory tail");
            constexpr I CAP=1000000000000LL;
            Vec d(n+1,CAP);
            Mask done;
            for(int i=0;i<n;++i)if(f.left[i])d[i]=0;
            I mu=CAP;
            // Reverse multi-source Dijkstra on i -> owner[j]. Each visit
            // completes distances to one more possible detour entrance.
            for(int pass=0;pass<=n;++pass){
                int p=-1;
                for(int i=0;i<=n;++i)if(!done[i]&&(p<0||d[p]>d[i]))p=i;
                if(p<0||d[p]>=mu)break;
                done.set(p);int j=mate[p];
                for(int i=0;i<=n;++i){
                    if(!done[i])d[i]=min(d[i],d[p]+c[i][j]);
                    if(i!=p&&f.right[j]&&f.left[i])mu=min(mu,d[p]+c[i][j]);
                }
                if(!mu)return;
            }
            for(auto &h:d)h=min(h,mu);
            r.value+=mu*f.demand;++r.rounds;
            for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)if(c[i][j]!=INF) {
                c[i][j]+=d[owner[j]]-d[i];
                if(f.left[i]&&f.right[j]&&mate[i]!=j)c[i][j]-=mu;
                if(c[i][j]<0)throw logic_error("negative residual");
            }
        };
        auto broken=[&](){
            auto sets=breakSets(mate,r);
            Mask all;all.set();
            for(auto A:sets)price({A,all,1});
        };
        if(mode==3)broken();
        for(auto s:parts)price(build(s,mode>=1));
        if(mode==2)broken();
        if(witnesses)for(auto& p:*witnesses) {
            I x=0,y=0;
            for(int i=0;i<=n;++i)x+=initial[i][p[i]],y+=c[i][p[i]];
            if(x<y+r.value)throw logic_error("residual accounting");
        }
        return r;
    }
    void check(I& perms,I& feasible,I& checks,I& audit) const {
        vector<vector<int>> witnesses;
        vector<int> p(n);
        iota(p.begin(),p.end(),0);
        vector<Cut> cuts;
        for(int mask=1;mask<(1<<n);++mask)cuts.push_back(build(Mask(mask),true));
        I opt=INF;
        do {
            ++perms;int prior=n;Mask seen;
            I cost=0;
            for(int v:p){
                if(seen.count()<size_t(lo[v])||seen.count()>size_t(hi[v])||(pre[v]&~seen).any()||initial[prior][v]==INF)break;
                seen.set(v);cost+=initial[prior][v];prior=v;
            }
            if(seen.count()!=size_t(n)||initial[prior][n]==INF)continue;
            opt=min(opt,cost+initial[prior][n]);++feasible;
            vector<int> fwd(n+1,n);
            fwd[n]=p.front();for(int j=1;j<n;++j)fwd[p[j-1]]=p[j];
            witnesses.push_back(fwd);
            for(const auto &f:cuts){
                int got=0;
                for(int j=0;j<n;++j)got+=f.left[p[j]]&&f.right[j+1==n?n:p[j+1]];
                if(got<f.demand)throw logic_error("invalid demand");
                ++checks;
            }
        }while(next_permutation(p.begin(),p.end()));
        for(int mode=0;mode<4;++mode)if(lift(mode,&witnesses,&audit).value>opt)throw logic_error("unsafe bound");
    }
};
#ifndef GSD_LIBRARY
int main(int argc,char**argv){
    if(argc==2&&string(argv[1])=="--selftest"){
        mt19937 gen(160721);
        I perms=0,feasible=0,checks=0,audit=0;
        for(int t=0;t<1000;++t) {
            int n=3+gen()%6;
            Graph g(n);
            vector<int> p(n);iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),gen);
            for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(gen()%10<unsigned(t%5))g.pre[p[i]].set(p[j]);
            for(int i=0;i<n;++i){if(t%4){g.lo[p[i]]=gen()%(i+1);g.hi[p[i]]=i+gen()%(n-i);}}
            for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j&&g.hi[i]<=g.lo[j])g.pre[j].set(i);
            g.setup();
            for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)if(i!=j&&gen()%5)g.initial[i][j]=gen()%101;
            p.push_back(n);
            for(int i=0;i<=n;++i)g.initial[p[i]][p[(i+1)%(n+1)]]=gen()%101;
            vector<int> m(n+1);iota(m.begin(),m.end(),0);
            do{shuffle(m.begin(),m.end(),gen);}while([&](){for(int i=0;i<=n;++i)if(m[i]==i)return true;return false;}());
            for(int i=0;i<=n;++i)g.initial[i][m[i]]=0;
            g.check(perms,feasible,checks,audit);
        }
        cout<<"cases 1000 permutations "<<perms<<" legal "<<feasible<<" cut_checks "<<checks<<" directional_demand_checks "<<audit<<" OK\n";return 0;
    }
    if(argc!=3){cerr<<"usage: gsd INSTANCE RC\n";return 1;}
    ifstream in(argv[1]),rc(argv[2]);
    int n,total,dummy,m;string token;
    if(!(in>>n>>token>>token)||n<2||n>=M||!(rc>>total>>dummy)||total!=n+1||dummy!=n)
        throw runtime_error("bad input");
    Graph g(n);
    for(int i=0;i<4*n+2*n*n;++i)in>>token;
    if(!(in>>m)||m<0||m>5000)throw runtime_error("bad DAG");
    for(int i=0;i<m;++i){int a,b;if(!(in>>a>>b)||min(a,b)<1||max(a,b)>n)throw runtime_error("bad edge");g.pre[b-1].set(a-1);}
    vector<int> lo(n),hi(n);for(int i=0;i<n;++i)if(!(in>>lo[i]>>hi[i])||lo[i]<1||lo[i]>hi[i]||hi[i]>n)throw runtime_error("bad window");
    if(!in)throw runtime_error("short instance");
    for(int i=0;i<n;++i)g.lo[i]=lo[i]-1,g.hi[i]=hi[i]-1;
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)
        if(i!=j&&hi[i]<=lo[j])g.pre[j].set(i);
    for(auto &row:g.initial)for(I &z:row) {
        if(!(rc>>z)||z < -1||z>100000000000000LL)throw runtime_error("bad cost");
        if(z<0)z=INF;
    }
    g.setup();
    for(int st=0;st<4;st++){
        auto t=clock();auto r=g.lift(st);
        cout<<argv[1]<<','<<st<<','<<r.pair<<','<<r.path<<','<<r.value<<','<<r.rounds<<','<<r.cuts<<','<<r.multi<<','<<r.maxK<<','<<1000.*(clock()-t)/CLOCKS_PER_SEC<<"\n";
    }
}
#endif
