// Standalone solver. Every ordering is represented internally with zero-based job ids.
#include <bits/stdc++.h>
namespace routing {
using namespace std;
using i64 = long long;
using Mask = uint64_t;
using Path = vector<int>;
using Timer = chrono::steady_clock;
const auto epoch=Timer::now();
double now(){return chrono::duration<double>(Timer::now()-epoch).count();}
constexpr double deadline=4.290;
constexpr int N=501, K=62;
constexpr i64 impossible=LLONG_MAX/4;
uint64_t state=20261208;
unsigned draw(){
    uint64_t v=(state+=0x9e3779b97f4a7c15ULL);
    v=(v^(v>>30))*0xbf58476d1ce4e5b9ULL;
    v=(v^(v>>27))*0x94d049bb133111ebULL;
    return unsigned((v^(v>>31))>>32);
}
int pick(int n){return int((uint64_t(draw())*n)>>32);}
double uniform(){return (draw()+.5)/4294967296.;}
int n,qn,low[N],high[N],duration[N],price[N],benefit[N][N],hazard[N][N];
i64 budget,offset;
vector<int> incoming[N],outgoing[N],linear;
bitset<N> before[N],after[N];
double unit,edge[N][N],leftWorth[N],rightWorth[N];
vector<int> links[N],origins[N];
struct Mark{
    i64 cost=impossible;
    int gain=0,risk=0;
    bool ok()const{return cost<=budget;}
    double merit()const{return log(max(1e-40,double(qn+gain)))-cost*unit-2e-6*risk;}
    bool superior(const Mark& b)const{
        if(cost==impossible)return false;
        if(!ok()||!b.ok())return cost<b.cost;
        return merit()>b.merit()+1e-13;
    }
};
struct Order{Path jobs; Mark score;};
Order record,frugal;
Mark measure(const Path& a){
    if(int(a.size())!=n)return {};
    bitset<N> seen;
    Mark r{offset};i64 t=0;
    for(int p=0;p<n;++p){
        int u=a[p];
        if(u<0||u>=n||seen[u]||p<low[u]||p>high[u]||(before[u]&~seen).any())return {};
        seen.set(u);
        if(p){
            r.gain+=benefit[a[p-1]][u];
            r.risk+=hazard[a[p-1]][u];
        }
        r.cost+=t*price[u];t+=duration[u];
    }
    return r;
}
bool registerOrder(const Order& o){
    if(o.score.cost<frugal.score.cost)frugal=o;
    if(!o.score.superior(record.score))return false;
    record=o;
    return true;
}
bool readData(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    i64 context,output;
    if(!(cin>>n>>context>>budget)||n<1||n>=N)return false;
    unit=1./budget;
    auto milli=[](){double x;cin>>x;return int(x*1000+.5);};
    for(int i=0;i<n;++i){
        qn+=milli();cin>>duration[i]>>price[i]>>output;
        offset+=context*price[i]+output*duration[i];
    }
    for(auto table:{benefit,hazard})
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)table[i][j]=milli();
    int count;cin>>count;
    while(count--){
        int a,b;cin>>a>>b;--a;--b;
        outgoing[a].push_back(b);incoming[b].push_back(a);
    }
    int deg[N]={};
    for(int i=0;i<n;++i){
        cin>>low[i]>>high[i];--low[i];--high[i];
        deg[i]=incoming[i].size();if(!deg[i])linear.push_back(i);
    }
    for(int k=0;k<n;++k){
        if(k>=int(linear.size()))return false;
        int i=linear[k];
        low[i]=max(low[i],int(before[i].count()));
        for(int j:outgoing[i]){
            before[j]|=before[i];before[j].set(i);
            low[j]=max(low[j],low[i]+1);
            if(--deg[j]==0)linear.push_back(j);
        }
    }
    for(int k=n;k--;){
        int j=linear[k];high[j]=min(high[j],n-1-int(after[j].count()));
        for(int i:incoming[j]){
            after[i]|=after[j];after[i].set(j);
            high[i]=min(high[i],high[j]-1);
        }
    }
    return true;
}
// In the first saturated deadline prefix, exactly all remaining slots are needed.
// Picking any released job inside it preserves feasibility of the interval matching.
double urgency[N];
void priceJobs(){
    double a=0,b=0,h[N],g[N],f[N][N]={};
    for(int i=0;i<n;i++){a+=duration[i];b+=price[i];}
    for(int i=0;i<n;i++){
        g[i]=duration[i]/max(1.,a);
        h[i]=g[i]+price[i]/b;
    }
    for(int it=0;it<32;it++)for(int i:linear)for(int j:outgoing[i]){
        double x=max(-f[i][j],(g[i]*h[j]-g[j]*h[i])/(h[i]+h[j]));
        f[i][j]+=x;g[i]-=x;g[j]+=x;
    }
    for(int i=0;i<n;i++)urgency[i]=g[i]/h[i];
}
void priceArcs(double scale){
    for(int i=0;i<n;i++){
        links[i].clear();origins[i].clear();
        leftWorth[i]=rightWorth[i]=-10.;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        edge[i][j]=benefit[i][j]/scale-2e-6*hazard[i][j];
        if(i==j||before[i][j]||low[i]+1>high[j]||high[i]+1<low[j]||(after[i]&before[j]).any())continue;
        links[i].push_back(j);origins[j].push_back(i);
        leftWorth[i]=max(leftWorth[i],edge[i][j]);
        rightWorth[j]=max(rightWorth[j],edge[i][j]);
    }
    for(int i=0;i<n;++i){
        leftWorth[i]=max(0.,leftWorth[i]);rightWorth[i]=max(0.,rightWorth[i]);
        for(int rev=0;rev<2;++rev){
            auto& v=rev?origins[i]:links[i];
            auto value=[&](int j){
                double d=urgency[i]-urgency[j];
                return n*(rev?edge[j][i]:edge[i][j])-.72*d*d;
            };
            int size=min(24,int(v.size()));
            partial_sort(v.begin(),v.begin()+size,v.end(),[&](int x,int y){return value(x)>value(y);});
            v.resize(size);
        }
    }
}
double defect(int u,int v){
    if(u==n||v==n)return 0.;
    return .5*(leftWorth[u]+rightWorth[v])-edge[u][v];
}
Order construct(int variant){
    int due[N]={},deg[N];bool used[N]={};
    for(int i=0;i<n;++i){++due[high[i]];deg[i]=incoming[i].size();}
    Path a;a.reserve(n);
    for(int pos=0;pos<n;pos++){
        int end=pos,sum=0;
        while(end<n&&(sum+=due[end])<end-pos+1)++end;
        int u=-1;double best=1e60;
        for(int j=0;j<n;j++)if(!used[j]&&!deg[j]&&low[j]<=pos&&high[j]<=end){
            double key=urgency[j];
            if(variant==0)key=double(duration[j])/price[j];
            if(variant>1){
                double e=pos?defect(a.back(),j)*n:0.;
                key+=(variant%3==0?.43:.78)*e+.045*uniform()+.056*(high[j]-pos)/n;
            }
            if(key<best)best=key,u=j;
        }
        if(u<0)return {};
        used[u]=true;--due[high[u]];a.push_back(u);
        for(int j:outgoing[u])--deg[j];
    }
    return {a,measure(a)};
}
// Improve the initializer, using the actual accumulated cost of all crossed jobs.
void align(Order& o,int len,bool cheap,double until){
    if(o.score.cost==impossible||len>=n)return;
    Path& a=o.jobs;
    int first=pick(n-len+1);
    auto get=[&](int i){return i<0||i>=n?n:a[i];};
    for(int it=0;it<=n-len;it++){
        if(!(it&31)&&now()>until)break;
        int l=(first+it)%(n-len+1),r=l+len;
        i64 timeSum=0,feeSum=0;
        int forward=n,backward=n;
        bitset<N> cannotLeft,cannotRight;
        for(int i=l;i<r;i++){
            int u=a[i];timeSum+=duration[u];feeSum+=price[u];
            cannotLeft|=before[u];cannotRight|=after[u];
            forward=min(forward,high[u]-i);backward=min(backward,i-low[u]);
        }
        int x=get(l-1),y=a[l],z=a[r-1],w=get(r),go=l;
        Mark best=o.score;
        auto consider=[&](int cut,i64 delta){
            if((cheap&&delta>=best.cost-o.score.cost)||(o.score.ok()&&o.score.cost+delta>budget))return;
            int h=get(cut-1),t=get(cut);
            auto diff=[&](int e[][N]){
                return e[x][w]+e[h][y]+e[z][t]-e[x][y]-e[z][w]-e[h][t];
            };
            Mark v{o.score.cost+delta,o.score.gain+diff(benefit),o.score.risk+diff(hazard)};
            if(cheap||v.superior(best)){go=cut;best=v;}
        };
        i64 change=0;
        for(int i=r;i<n&&i<r+forward;i++){
            int b=a[i];if(i-len<low[b]||cannotRight[b])break;
            change+=feeSum*duration[b]-timeSum*price[b];
            consider(i+1,change);
        }
        change=0;
        for(int i=l-1;i>=0&&i>=l-backward;--i){
            int b=a[i];if(i+len>high[b]||cannotLeft[b])break;
            change+=timeSum*price[b]-feeSum*duration[b];
            consider(i,change);
        }
        if(go<l)rotate(a.begin()+go,a.begin()+l,a.begin()+r);
        if(go>r)rotate(a.begin()+l,a.begin()+r,a.begin()+go);
        o.score=best;
    }
    registerOrder(o);
}
// Whole-instance prefix lattice for short overlapping time intervals.
// Each layer uses a fresh bit numbering. A path is restored via label parents.
struct Lattice{
    struct Vertex{Mask used;int time,head;float rank;};
    struct Value{float reward;int job,prev,trace;};
    struct Parent{int parent;int job;};
    static constexpr int H=1<<18,Capacity=12500000;
    int id[H],version[H],iteration;
    Parent parent[Capacity];
    Mask flag[N],dependencies[N],expire[N];
    Path usable[N];
    bool number(){
        Mask busy=0;
        for(int k=0;k<n;k++){
            for(int i=0;i<n;i++)if(low[i]==k){
                if(busy==~Mask(0))return false;
                flag[i]=(~busy)&(busy+1);busy|=flag[i];
            }
            for(int i=0;i<n;i++)if(low[i]<=k&&high[i]>=k){
                usable[k].push_back(i);
                if(k==high[i])expire[k]|=flag[i];
            }
            busy&=~expire[k];
        }
        return true;
    }
    void sweep(int width,double ratio,double until){
        double denom=max(1.,qn+record.score.gain*ratio);
        int paths=0;
        vector<Vertex> old={{0,0,0,0}},row;
        vector<Value> last={{0,n,-1,-1}},next;
        for(int k=0;k<n;k++){
            if(now()>=until)return;
            ++iteration;row.clear();next.clear();
            for(int j:usable[k]){
                dependencies[j]=0;
                for(int u:incoming[j])if(high[u]>=k)dependencies[j]|=flag[u];
            }
            for(auto& v:old){
                Mask critical=expire[k]&~v.used;
                if(critical&(critical-1))continue;
                for(int i:usable[k]){
                    if(critical&&critical!=flag[i])continue;
                    if((flag[i]&v.used)||(dependencies[i]&~v.used))continue;
                    Mask mask=(v.used|flag[i])&~expire[k];
                    double best=-1e80;
                    int ptr=-1;
                    for(int x=v.head;x>=0;x=last[x].prev){
                        const Value& e=last[x];
                        double z=e.reward+n*(benefit[e.job][i]/denom-2e-6*hazard[e.job][i]);
                        if(z>best){best=z;ptr=e.trace;}
                    }
                    best-=n*unit*v.time*price[i];
                    unsigned h=(mask*0x8da6b343c32762a9ULL)>>(64-18);
                    while(version[h]==iteration&&row[id[h]].used!=mask)h=(h+1)&(H-1);
                    if(version[h]!=iteration){
                        if(row.size()>=H/2)return;
                        version[h]=iteration;id[h]=row.size();
                        row.push_back({mask,v.time+duration[i],-1,-1e30f});
                    }
                    auto& out=row[id[h]];
                    if(paths>=Capacity)return;
                    parent[paths]={ptr,i};
                    next.push_back({float(best),i,out.head,paths++});
                    out.head=next.size()-1;
                    out.rank=max(out.rank,float(best));
                }
            }
            if(row.empty())return;
            if(int(row.size())>width){
                double slope=0.;
                if(k+1<n){
                    i64 sum=0;for(int j=0;j<n;j++)if(high[j]>k)sum+=price[j];
                    slope=n*unit*sum;
                }
                nth_element(row.begin(),row.begin()+width,row.end(),[&](const Vertex& a,const Vertex& b){
                    return a.rank-slope*a.time>b.rank-slope*b.time;
                });
                row.resize(width);
            }
            old.swap(row);last.swap(next);
        }
        for(auto& v:last){
            Path a(n);int end=n;
            for(int i=v.trace;i>=0;i=parent[i].parent)a[--end]=parent[i].job;
            registerOrder({a,measure(a)});
        }
    }
    void solve(){
        if(!number())return;
        for(int width:{600,1800,4500,7600,13000,20000}){
            if(now()>=deadline)break;
            sweep(width,1.,deadline);
        }
    }
} lattice;
// A vertex is an interval between two retained neighbors. Moving the
// contents of i into j is an arc, valued from prefix lengths and fees.
// A cycle is priced approximately on the graph, then scored in full.
struct CircuitSearch{
    static constexpr int P=950,D=8,H=13;
    struct Section{int a,b,l,r,x,y; i64 t,p;double self;};
    struct Arc{double w;int j;};
    Section z[P];
    Arc adj[P][H];int deg[P];
    int ids[N];i64 T[N],F[N];
    Order source,best;
    int count;
    double reward[N][N];
    int vertex(int i)const{return i<0||i>=n?n:source.jobs[i];}
    void initPrices(){
        for(int u=0;u<n;u++)for(int v=0;v<n;v++)
            reward[u][v]=n*(edge[u][v]-.5*(leftWorth[u]+rightWorth[v]));
    }
    void sites(int spread){
        auto& a=source.jobs;
        T[0]=F[0]=0;
        for(int j=0;j<n;j++){
            ids[a[j]]=j;
            T[j+1]=T[j]+duration[a[j]];F[j+1]=F[j]+price[a[j]];
        }
        bitset<N> starts;
        count=0;
        int span=min(146,n+1);
        for(int step=0;step<span*3&&count+7<P;step++){
            int x=pick(n+1);
            if(step%3==0){
                auto weakness=[&](int k){return defect(vertex(k-1),vertex(k));};
                for(int b=0;b<6;b++){int y=pick(n+1);if(weakness(y)>weakness(x))x=y;}
            }
            if(starts[x])continue;
            starts.set(x);
            for(int len:{0,1,2,3,4+pick(3),7+pick(spread)}){
                int j=x+len;if(j>n)continue;
                int l=vertex(x-1),r=vertex(j);
                int u=vertex(x),v=vertex(j-1);
                double self=len?reward[l][u]+reward[v][r]:reward[l][r];
                z[count++]={x,j,l,r,u,v,T[j]-T[x],F[j]-F[x],self};
            }
            if(starts.count()>=size_t(span))break;
        }
    }
    bool conflict(int x,int y)const{return z[x].a<=z[y].b&&z[y].a<=z[x].b;}
    double estimate(int x,int y)const{
        const Section &u=z[x],&v=z[y];
        if(conflict(x,y))return -1e80;
        if(!u.p)return v.p?reward[v.l][v.r]-v.self:-1.e80;
        int len=u.b-u.a;
        if(v.a+6<low[u.x]||v.a>high[u.x]+6||
           v.a+len+5<low[u.y]||v.a+len-1>high[u.y]+6)return -1e80;
        i64 d=(T[v.a]-T[u.a])*u.p-(F[v.a]-F[u.a])*u.t;
        if(u.a<v.a)d+=(u.t*v.p-u.p*v.t)/2;
        double a=reward[v.l][u.x]+reward[u.y][v.r]-v.self-n*unit*d;
        return a;
    }
    void graph(double eps){
        for(int i=0;i<count;i++){
            auto row=adj[i];int k=0;
            for(int j=0;j<count;j++){
                double w=estimate(i,j);
                if(w<-.58)continue;
                w+=eps*(uniform()-.5);
                if(k==H&&row[H-1].w>=w)continue;
                int h=min(H-1,k);if(k<H)k++;
                while(h&&row[h-1].w<w){row[h]=row[h-1];--h;}
                row[h]={w,j};
            }
            deg[i]=k;
        }
    }
    struct Trace{double dist;int route[D];};
    void test(const Trace& tr,int d){
        pair<int,int> arcs[D];
        for(int i=0;i<d;i++){
            int a=tr.route[i],b=tr.route[(i+1)%d];
            arcs[i]={z[b].a,i};
        }
        sort(arcs,arcs+d);
        int read=0,at=0;
        Path q(n);
        for(int k=0;k<d;k++){
            int i=arcs[k].second;
            auto &u=z[tr.route[i]],&v=z[tr.route[(i+1)%d]];
            for(;read<v.a;read++){
                int x=source.jobs[read];if(at<low[x]||at>high[x])return;
                q[at++]=x;
            }
            for(int j=u.a;j<u.b;j++){
                int x=source.jobs[j];if(at<low[x]||at>high[x])return;
                q[at++]=x;
            }
            read=v.b;
        }
        copy(source.jobs.begin()+read,source.jobs.end(),q.begin()+at);
        Mark value=measure(q);
        if(value.superior(best.score))best={move(q),value};
    }
    void relax(){
        static Trace bank[2][P];auto cur=bank[0],next=bank[1];
        for(int i=0;i<count;i++)cur[i]={0.,{i}};
        for(int d=1;d<=D;d++){
            for(int i=0;i<count;i++)next[i].dist=-1e40;
            for(int i=0;i<count;i++){
                auto& t=cur[i];
                if(t.dist<-10.)continue;
                if(d>1&&t.dist+estimate(i,t.route[0])>-.033)test(t,d);
                if(d==D)continue;
                for(int j=0;j<deg[i];j++){
                    auto e=adj[i][j];
                    double x=t.dist+e.w;
                    if(next[e.j].dist>=x)continue;
                    bool ok=true;
                    for(int k=0;k<d-1;k++)if(conflict(e.j,t.route[k])){ok=false;break;}
                    if(!ok)continue;
                    next[e.j]=t;next[e.j].route[d]=e.j;next[e.j].dist=x;
                }
            }
            swap(cur,next);
        }
    }
    void search(){
        initPrices();source=record;best=record;
        int age=0;
        while(now()<deadline){
            sites(3+min(12,age));graph(min(.19,.008+age*.005));relax();
            if(registerOrder(best)){
                source=best;age=0;
            }else if(++age%9==0){
                auto b=source;
                align(b,1+pick(min(14,n)),false,deadline);
                if(record.score.superior(best.score)){best=source=record;age=0;}
            }
        }
    }
} circuits;
void solve(){
    priceJobs();
    priceArcs(max(1.,qn+87000.*(n-1)));
    int span=0;
    for(int i=0;i<n;i++)span+=high[i]-low[i];
    for(int pass=0;pass<10&&now()<.5;pass++){
        Order a=construct(pass);if(a.jobs.empty())continue;
        registerOrder(a);
        if(span==0||n<=1)return;
        if(pass<2||!a.score.ok())for(int w:{1,2,1,3,1,4})align(a,w,true,.51);
        for(int w:{2,1,3,4,1,2,1,5,6,3,2,1})align(a,w,false,.52);
    }
    if(record.jobs.empty())return;
    if(span<n*65)lattice.solve();
    if(now()<deadline){
        priceArcs(max(1,qn+record.score.gain));circuits.search();
    }
}
}
int main(){
    using namespace routing;
    if(!readData())return 0;
    solve();
    if(record.jobs.empty())record.jobs=linear;
    for(int i=0;i<n;i++)cout<<record.jobs[i]+1<<(i+1==n?'\n':' ');
}
