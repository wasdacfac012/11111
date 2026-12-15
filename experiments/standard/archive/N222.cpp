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
// A partial path contains a scheduled sequence followed by an unplaced packet.
// A transition places that packet, ejecting a new packet of a different size.
// There is no fixed hole or placeholder in the scheduled sequence.
constexpr int Packet=5,Width=10;
double gain[N][N],excess[N][N],front[N];
void buildPrices(){
    for(int i=0;i<n;i++){
        front[i]=0;
        for(int j=0;j<n;j++){
            double d=n*unit*(i64(duration[i])*price[j]-i64(duration[j])*price[i]);
            excess[i][j]=max(0.,d);
            if(!after[i][j])front[i]+=excess[i][j];
            gain[i][j]=n*(edge[i][j]-.5*(leftWorth[i]+rightWorth[j]));
        }
    }
}
struct Partial{
    int length;
    int seq[N];
    double key;
    bitset<N> used;
    void open(const Path& x,int i,int cnt){
        length=n-cnt;key=0;used.reset();
        copy_n(x.begin(),i,seq);
        copy(x.begin()+i+cnt,x.end(),seq+i);
        copy_n(x.begin()+i,cnt,seq+length);
        for(int j=length;j<n;j++)used.set(seq[j]);
    }
    void exchange(const Partial& a,int i,int k,double v){
        int r=a.length,s=n-r;
        length=n-k;key=v;used=a.used;
        copy_n(a.seq,i,seq);
        copy_n(a.seq+r,s,seq+i);
        copy(a.seq+i+k,a.seq+r,seq+i+s);
        copy_n(a.seq+i,k,seq+length);
        for(int j=length;j<n;j++)used.set(seq[j]);
    }
};
struct PacketChoice{double merit;int parent,place,size,out;};
struct Transfer{
    Partial active[Width],future[Width];
    PacketChoice choices[Width];
    int cnt,beam;
    Order best;
    double stop,stiff;
    int tag=0,visited[N];
    void expand(int from,int deep){
        auto& path=active[from];auto& q=path.seq;
        int m=path.length,L=n-m,x=q[m],y=q[n-1],positions[N];
        for(int i=0;i<n;i++)positions[q[i]]=i;
        int minPos=0,maxPos=m;
        int t[N]={},p[N]={},left[N]={},right[N]={},need[N]={};
        for(int i=0;i<m;i++){
            int v=q[i];
            t[i+1]=t[i]+duration[v];p[i+1]=p[i]+price[v];
            left[i+1]=max(left[i],low[v]-i);
            need[i+1]=min(need[i],high[v]-i);
        }
        for(int i=m;i--;)right[i]=max(right[i+1],i+L-high[q[i]]);
        int W=0,R=0;double charge=0;
        bitset<N> pre,post;
        for(int i=m;i<n;i++){
            int v=q[i];W+=duration[v];R+=price[v];
            charge+=front[v];
            minPos=max(minPos,low[v]-(i-m));
            maxPos=min(maxPos,high[v]-(i-m));
            pre|=before[v];post|=after[v];
            for(int j=m;j<i;j++)charge-=excess[v][q[j]]+excess[q[j]][v];
        }
        int first=m,final=-1;
        for(int i=0;i<m;i++){
            int v=q[i];
            if(pre[v])final=i;
            if(post[v])first=min(first,i);
        }
        minPos=max(minPos,final+1-Packet);
        maxPos=min(maxPos,first);
        double close=-1e100;int place=-1;
        auto test=[&](int a){
            if(a<minPos||a>maxPos||visited[a]==tag)return;
            visited[a]=tag;
            int u=a?q[a-1]:n,h=a<m?q[a]:n;
            if(need[a]<0)return;
            double f=charge+n*unit*(i64(t[a])*R-i64(p[a])*W);
            double delta=path.key+gain[u][x]-gain[u][h];
            double g=0;
            for(int k=0;k<=min(Packet,m-a);k++){
                int b=a+k;
                if(k){
                    int v=q[b-1];
                    if(path.used[v])break;
                    g+=front[v];
                    for(int j=a;j<b-1;j++)g-=excess[v][q[j]]+excess[q[j]][v];
                    for(int j=m;j<n;j++){
                        f-=excess[q[j]][v];
                        g-=excess[v][q[j]];
                    }
                }
                if(b<=final||left[a]>k||right[b]>k)continue;
                int w=b<m?q[b]:n;
                double d=g+n*unit*(i64(t[a])*(p[b]-p[a])-i64(p[a])*(t[b]-t[a]));
                double v=delta+gain[y][w]-stiff*(f-d);
                if(!k){
                    if(v>close){close=v;place=a;}
                    continue;
                }
                v-=.014*(k-L);
                v-=gain[q[b-1]][w];
                if(cnt==beam&&v<=choices[cnt-1].merit)continue;
                int pos=0;while(pos<cnt&&choices[pos].out!=h)++pos;
                if(pos<cnt&&choices[pos].merit>=v)continue;
                if(pos==cnt){pos=min(pos,beam-1);cnt=min(cnt+1,beam);}
                while(pos>0&&choices[pos-1].merit<v){choices[pos]=choices[pos-1];--pos;}
                choices[pos]={v,from,a,k,h};
            }
        };
        ++tag;
        if(!deep||m<90){
            for(int i=minPos;i<=maxPos;i++)test(i);
        }else{
            for(int v:origins[x])test(positions[v]+1);
            for(int v:links[y])for(int j=0;j<=Packet;j++)test(positions[v]-j);
            int center=clamp(int(.5*(minPos+maxPos)),0,m);
            for(int j=-8;j<=8;j++)test(center+j);
        }
        if(place>=0){
                    int a=place; Path z(n);
                    copy_n(q,a,z.begin());copy_n(q+m,L,z.begin()+a);copy(q+a,q+m,z.begin()+a+L);
                    auto o=measure(z);
                    if(o.superior(best.score))best={move(z),o};
        }
    }
    Order run(const Order& start,int seat,int len,int depth,int width,double limit){
        best=start;stop=limit;beam=width;
        active[0].open(start.jobs,seat,len);
        int alive=1;
        stiff=1.;
        for(int z=0;z<depth&&alive&&now()<stop;z++){
            cnt=0;
            for(int i=0;i<alive;i++)expand(i,z);
            if(best.score.superior(start.score))break;
            alive=cnt;
            for(int i=0;i<cnt;i++){
                auto c=choices[i];
                future[i].exchange(active[c.parent],c.place,c.size,c.merit);
            }
            for(int i=0;i<cnt;i++)active[i]=future[i];
        }
        return best;
    }
} transfer;
void solve(){
    priceJobs();priceArcs(max(1.,qn+86000.*(n-1)));
    int span=0;
    for(int i=0;i<n;i++)span+=high[i]-low[i];
    for(int v=0;v<9&&now()<.42;v++){
        Order a=construct(v);if(a.jobs.empty())continue;
        registerOrder(a);
        if(n<=1||span==0)return;
        if(v<2||!a.score.ok())for(int len:{1,2,1,3,2})align(a,len,true,.45);
        for(int len:{1,2,3,1,4,2,1,6,3,2,1})align(a,len,false,.45);
    }
    if(record.jobs.empty())return;
    if(span<n*65)lattice.solve();
    priceArcs(max(1,qn+record.score.gain));buildPrices();
    int age=0;
    while(now()<deadline){
        int len=1+pick(min(n-1,1+pick(Packet)));
        int a=pick(n-len+1);
        auto loss=[&](int i){
            if(i==0||i==n)return 0.;
            return defect(record.jobs[i-1],record.jobs[i]);
        };
        for(int i=0,tries=pick(12);i<tries;i++){
            int k=pick(n-len+1);
            if(loss(k)+loss(k+len)>loss(a)+loss(a+len))a=k;
        }
        Order b=transfer.run(record,a,len,6+min(13,age/35),4+pick(5),deadline);
        if(registerOrder(b))age=0;else ++age;
        if(age&&age%80==0){
            auto c=record;
            align(c,1+pick(12),false,deadline);
        }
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
