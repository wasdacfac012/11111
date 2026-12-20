// Research C++17 single-thread primal solver. No pretrained prices.
#include "../tight/common.hpp"
#include "cycle.hpp"
#define GSD_LIBRARY
namespace exchange {
#include "../refs/gsd/gsd.cpp"
}
using namespace routing;
namespace orbit {
using Bits=bitset<Max>;
using Route=array<short,Max>;
int N;
I64 inversion[Max][Max],initialFee[Max];bool tight;
double H;
I64 smithBound,penalty[Max][Max],rebate[Max][Max];
exchange::Matrix residual;
Seq smith,ranked,answer;
Bits due[Max],future[Max];
double best=-1e100,limit=4.07;
mt19937_64 rng(1);
long long tested,states,completions,legal,trips,kept,strict;
double scoreOf(const Sol& s){
    if(s.bill>capB)return -1e100;
    return log(double(Q+s.arcs.gain)+1e-9)-double(s.arcs.risk)/500000-s.bill*invB;
}
void accept(Seq p){
    ++completions;
    auto s=eval(p);
    double val=scoreOf(s);
    if(s.bill<=capB)++legal;
    if(val>best)best=val,answer=move(p);
}
void warm(){
    N=n+1;
    smith=ranked=topo;
    stable_sort(smith.begin(),smith.end(),[](int i,int j){return flip(job[i],job[j])>0;});
    sort(ranked.begin(),ranked.end(),[](int i,int j){return Lo[i]<Lo[j];});
    I64 p=0;smithBound=fixedBill;
    for(int i:smith)smithBound+=p*job[i].fee,p+=job[i].tok;
    for(int t=0;t<n;t++)for(int i=0;i<n;i++){
        due[t][i]=Hi[i]<=t;
        future[t][i]=Lo[i]>=t;
    }
    tight=(capB-smithBound)*invB<.2;
    for(int i=0;i<n;++i)for(int j=0;j<n;++j){
        inversion[i][j]=max(0LL,flip(job[j],job[i]));
        initialFee[i]+=inversion[i][j];
    }
    // A feasible interval order with Smith as the tie breaker.
    Seq route;Bits visited;
    for(int t=0;t<n;t++){
        int d[Max]={},cut=n-1;
        for(int i=0;i<n;i++)if(!visited[i])++d[Hi[i]];
        for(int i=t,b=0;i<n;i++)if((b+=d[i])>=i-t+1){cut=i;break;}
        int x=-1;
        for(int i:smith)if(!visited[i]&&Lo[i]<=t&&Hi[i]<=cut&&(preds[i]&~visited).none()){
            x=i;break;
        }
        if(x<0)return;
        route.push_back(x);visited.set(x);
    }
    accept(route);
}
void metric(double price,const Seq& reference){
    H=max(1.,double(Q)+80000.*(n-1));
    exchange::Graph g(n);
    exchange::Matrix d(N,exchange::Vec(N,exchange::INF));
    // First variation of antisymmetric pairwise cost about a full order.
    // A second assignment controls positional residuals and holes.
    if(!flat){
        exchange::Graph positions(n-1);
        exchange::Matrix value(n,exchange::Vec(n,exchange::INF)),reg;
        Seq match;
        Load before{};
        for(int t=0;t<n;++t){
            Load center=before+before+job[reference[t]];
            for(int j=0;j<n;++j)if(Lo[j]<=t&&Hi[j]>=t){
                double a=H*flip(job[j],center)*invB*price*.5;
                value[t][j]=llround(clamp(a,-1e13,1e13));
            }
            before=before+job[reference[t]];
        }
        positions.minAssign(value,match,&reg);
        for(int t=0;t<n;++t)for(int j=0;j<n;++j)penalty[t][j]=reg[t][j];
    }
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)if(i!=j){
        I64 m=INF;
        if(i==n){
            if(Lo[j])continue;
            m=penalty[0][j];
        }else if(j==n){
            if(Hi[i]!=n-1)continue;
            m=penalty[n-1][i];
        }else{
            if(preds[i][j]||(succs[i]&preds[j]).any())continue;
            int l=max(Lo[i]+1,Lo[j]),r=min(Hi[i]+1,Hi[j]);
            if(l>r)continue;
            for(int t=l;t<=r;++t)m=min(m,penalty[t-1][i]+penalty[t][j]);
        }
        d[i][j]=m+llround(H*arc[i][j].risk/500000)-arc[i][j].gain;
        rebate[i][j]=m;
    }
    Seq mate;
    g.minAssign(d,mate,&residual);
}
I64 cost(int i,int j,int t){
    if(residual[i][j]==exchange::INF)return INF;
    return residual[i][j]-rebate[i][j]+penalty[t?t-1:n][i]+penalty[t][j];
}
struct WindowState{Bits used,early,late;};
bool force(const WindowState& a,int i,int s,int t,WindowState& b){
    if(a.used[i]||t<Lo[i]||t>Hi[i])return false;
    b.used=a.used;b.used.set(i);
    if(t>=s){
        if(a.early[i])return false;
        b.early=(a.early|preds[i]|due[t])&~b.used;
        b.late=(a.late|succs[i]|future[s])&~b.used;
        if((b.early&b.late).any()||int(b.early.count())>s||int(b.late.count())>n-t-1)return false;
    }else{
        if((preds[i]&~a.used).any()||(due[t]&~b.used).any())return false;
    }
    return true;
}
// EDF feasibility on two holes. Previous propagation makes window endpoints
// monotone along all outstanding comparable pairs.
bool possible(const WindowState& b,int s,int t){
    if(freeRun)return true;
    int from=t<s?t+1:0,to=t<s?s:n;
    int start[Max],next[Max],end[Max],count[Max]={};
    fill_n(start,n,-1);
    for(int x:ranked)if(!b.used[x]){
        int lo=Lo[x],hi=Hi[x];
        if(t>=s){
            if(b.early[x])hi=min(hi,s-1);
            if(b.late[x])lo=max(lo,t+1);
            if(lo>=s&&lo<=t)lo=t+1;
        }else lo=max(lo,from);
        if(lo>hi||lo>=to)return false;
        next[x]=start[lo];start[lo]=x;end[x]=hi;
    }
    Bits active;
    for(int r=from;r<to;++r){
        if(t>=s&&r>=s&&r<=t){r=t;continue;}
        for(int x=start[r];x>=0;x=next[x])active.set(end[x]),++count[end[x]];
        int h=active._Find_first();
        if(h==Max||h<r)return false;
        if(!--count[h])active.reset(h);
    }
    return true;
}
// Bill of real suffix already fixed. Before reaching the dummy, each
// unknown job must lie on one side of the current segment. After wrapping,
// all unfinished jobs lie after the growing prefix and before the suffix.
struct Bill{
    array<I64,Max> l{},r{};
    I64 fixed=0;
};
bool billShift(const Bill& a,const WindowState& b,int i,int s,int t,Bill& v){
    if(t==n){
        // All unfinished to the left of the suffix.
        v.fixed=a.fixed;
        for(int j=0;j<n;++j)if(!b.used[j])v.fixed+=a.l[j];
        if(v.fixed>capB-smithBound)return false;
        if(s==n)copy_n(initialFee,n,v.r.begin());
        else{
            for(int j=0;j<n;++j)if(!b.used[j]){
                I64 x=0;
                for(int y=0;y<n;++y)if(!b.used[y])x+=inversion[j][y];
                v.r[j]=x;
            }
        }
    }else if(t>=s){
        v.fixed=a.fixed+a.r[i];
        if(v.fixed>capB-smithBound)return false;
        I64 lower=v.fixed;
        for(int j=0;j<n;++j)if(!b.used[j]){
            I64 l=v.l[j]=a.l[j]+inversion[j][i];
            I64 r=v.r[j]=a.r[j]+inversion[i][j];
            lower+=b.early[j]?l:b.late[j]?r:min(l,r);
        }
        if(lower>capB-smithBound)return false;
    }else{
        v.fixed=a.fixed+a.r[i];
        if(v.fixed>capB-smithBound)return false;
        for(int j=0;j<n;++j)v.r[j]=a.r[j]-inversion[j][i];
    }
    return true;
}
struct State{
    Bill bill;
    WindowState w;
    Route path{};
    I64 paid=0;
    uint64_t hash=0;
    int last=-1,first=-1;
};
struct Proposal{
    int parent,j;
    I64 paid;
    uint64_t hash;
    double order;
    bool operator<(const Proposal& q)const{
        return tie(order,parent,j)<tie(q.order,q.parent,q.j);
    }
};
uint64_t salt[Max];
int anchor=0;
I64 estimate(){
    if(answer.empty()){anchor=n;return INF/4;}
    Seq p=answer;p.push_back(n);
    vector<I64> z;
    I64 total=0;
    for(int t=0;t<N;t++){
        I64 v=cost(p[t],p[(t+1)%N],(t+1)%N);
        z.push_back(v);
        total+=v;
    }
    for(I64& x:z)x=x*N-total-1;
    anchor=cycle::lastMaxPrefix(z);
    return total;
}
void construct(int s,int width,double noise,bool prune){
    I64 target=estimate();
    if(s<0)s=anchor;
    vector<State> active(1),pool;
    for(int depth=0;depth<N;depth++){
        if(sec()>limit)return;
        int t=(s+depth)%N;
        vector<Proposal> all;
        all.reserve((1+active.size())*N);
        for(int h=0;h<int(active.size());++h){
            auto& a=active[h];
            int lo=t==n?n:0,hi=t==n?N:n;
            for(int j=lo;j<hi;j++){
                if(t!=n&&(a.w.used[j]||Lo[j]>t||Hi[j]<t))continue;
                if(t<n&&t>=s&&a.w.early[j])continue;
                if(t<s&&(preds[j]&~a.w.used).any())continue;
                if(tight&&t<n&&a.bill.fixed+a.bill.r[j]>capB-smithBound)continue;
                ++tested;
                I64 edge=depth?cost(a.last,j,t):0;
                if(edge>=INF)continue;
                I64 v=a.paid+edge;
                if(prune&&depth&&(__int128)v*N>=(__int128)depth*target)continue;
                if(depth==n){
                    I64 last=cost(j,a.first,s);
                    if(last>=INF)continue;
                    v+=last;
                }
                double order=v;
                if(!depth&&s<n)order=penalty[s][j];
                if(noise>0)order+=noise*double(rng()>>32)*0x1p-32;
                all.push_back({h,j,v,a.hash^salt[j],order});
            }
        }
        pool.clear();pool.reserve(width);
        unordered_set<uint64_t> dedup;dedup.reserve(width*2);
        for(int left=0;left<int(all.size())&&int(pool.size())<width;){
            int right=min<int>(all.size(),left+width*3);
            if(right<int(all.size()))nth_element(all.begin()+left,all.begin()+right,all.end());
            sort(all.begin()+left,all.begin()+right);
            for(int r=left;r<right&&int(pool.size())<width;r++){
                auto e=all[r];auto& a=active[e.parent];
                auto key=e.hash+salt[e.j]+(depth?salt[a.first]*3:0);
                if(dedup.count(key))continue;
                WindowState b;
                if(t!=n){
                    if(!force(a.w,e.j,s,t,b)||!possible(b,s,t))continue;
                }else b=a.w;
                Bill next;
                if(tight&&!billShift(a.bill,b,e.j,s,t,next))continue;
                ++states;
                dedup.insert(key);
                State &z=pool.emplace_back();
                if(tight)z.bill=next;
                z.w=b;z.paid=e.paid;z.hash=e.hash;
                z.first=depth?a.first:e.j;z.last=e.j;
                z.path=a.path;z.path[t]=e.j;
            }
            left=right;
        }
        if(pool.empty())return;
        active.swap(pool);
    }
    if(prune)++strict;
    for(auto& a:active){
        Seq p(a.path.begin(),a.path.begin()+n);
        if(tight&&eval(p).bill!=smithBound+a.bill.fixed)throw runtime_error("ledger mismatch");
        accept(p);
    }
    ++kept;
}
void solve(bool cyclic){
    warm();
    if(n<=1)return;
    for(int i=0;i<=n;i++)salt[i]=rng();
    double slack=(capB-smithBound)*invB;
    double price=slack<.01?min(300.,.1/max(.0001,slack)):1.;
    metric(price,smith);
    while(sec()<limit){
        auto i=trips++;
        if(i&&i%6==0&&!answer.empty()&&sec()+.12<limit&&!flat)metric(price,answer);
        int s=!cyclic||!i?n:i%3==1?-1:int(rng()%n);
        double noise=!i?0:double(3000+(i%4)*3000);
        construct(s,i?32:64,noise,cyclic&&i%3==1);
    }
}
}
#ifndef ROTATION_LIBRARY
int main(int argc,char**argv){
    using namespace orbit;
    if(argc>1)limit=stod(argv[1]);
    if(argc>2)rng.seed(stoull(argv[2]));
    bool cyclic=argc<=3||stoi(argv[3])!=0;
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    solve(cyclic);
    cerr<<sec()<<" trips="<<trips<<" kept="<<kept<<" strict="<<strict<<" tested="<<tested<<" accepted="<<states<<" completed="<<completions<<" legal="<<legal<<"\n";
    if(answer.empty())return 1;
    for(int u:answer)cout<<u+1<<' ';
    cout<<'\n';
}
#endif
