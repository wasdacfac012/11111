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
// Price each successor via simultaneous bids. A task with no alternative
// receives a different reserve price from a task with many close substitutes.
float value[N][N],reserveBid[N][N],surcharge[N][N];
void auction(){
    double ask[N]={},offer[N]={},best[N],second[N];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        value[i][j]=n*edge[i][j];
    }
    for(int round=0;round<17;round++){
        fill_n(best,n,-10.);fill_n(second,n,-10.);
        for(int u=0;u<n;u++){
            double hi=-10.,other=-10.;int dest=-1;
            for(int v:links[u]){
                double delta=urgency[u]-urgency[v];
                double bid=value[u][v]-ask[v]-.42*delta*delta;
                if(bid>hi)other=hi,hi=bid,dest=v;
                else other=max(other,bid);
            }
            offer[u]=hi;
            if(dest>=0){
                double q=ask[dest]+clamp(hi-other,.001,.07);
                if(q>best[dest])second[dest]=best[dest],best[dest]=q;
                else second[dest]=max(second[dest],q);
            }
        }
        for(int i=0;i<n;i++){
            if(second[i]>-1)ask[i]=.65*ask[i]+.35*second[i];
            else if(best[i]<-1)ask[i]*=.93;
        }
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        double direct=.5*n*(leftWorth[i]+rightWorth[j]);
        double price=clamp(offer[i]+ask[j],direct-.085,direct+.085);
        reserveBid[i][j]=.62*direct+.38*price;
    }
}
struct Schedule{
    int seq[N],pos[N];
    i64 work[N],fees[N];
    Mark score;
    double tax;
    void rebuild(int a,int b){
        for(int j=a;j<b;j++){
            int u=seq[j];pos[u]=j;
            work[j+1]=work[j]+duration[u];fees[j+1]=fees[j]+price[u];
        }
    }
    int a(int k)const{return k<0||k>=n?n:seq[k];}
    void init(const Order& source){
        copy_n(source.jobs.begin(),n,seq);work[0]=fees[0]=0;
        rebuild(0,n);score=source.score;tax=0.;
        for(int k=1;k<n;k++)tax+=surcharge[seq[k-1]][seq[k]];
    }
    bool valid(int i,int j,int k)const{
        if(k-1>high[seq[j-1]]||i<low[seq[j]])return false;
        for(int z=i;z<j;z++){
            int x=seq[z];if(z+k-j>high[x])return false;
            if(2*j<=i+k)for(int v:outgoing[x])if(pos[v]>=j&&pos[v]<k)return false;
        }
        for(int z=j;z<k;z++){
            int x=seq[z];if(z+i-j<low[x])return false;
            if(2*j>i+k)for(int v:incoming[x])if(pos[v]>=i&&pos[v]<j)return false;
        }
        return true;
    }
};
// Queue candidates from different depths together. Closing the outstanding
// directed connection gives a complete schedule at every step.
struct Offer{
    double priority;
    int origin,i,j,k,hole,u,v,depth;
    Mark score;
    double tax;
    bool operator<(const Offer& b)const{return priority<b.priority;}
};
struct Exchange{
    Schedule nodes[104];
    int stamped[N][N],serial=0;
    priority_queue<Offer> frontier;
    Order current;
    double target;
    int start;
    void propose(int who,int h,int depth,int quota){
        const Schedule& r=nodes[who];
        int head=r.a(h-1),tail=r.a(h);
        int L=depth?7:12;
        double best=-1e9;
        Offer list[10];int size=0;
        double base=n*r.score.merit()-r.tax,margin=.87+.11*uniform();
        auto join=[&](int x,int y){
            if(x<0||y<0||x>n||y>n)return;
            int i=min(h,min(x,y)),k=max(h,max(x,y)),j=h+x+y-i-k;
            if(i==j||j==k||!((h<x&&x<y)||(x<y&&y<h)||(y<h&&h<x)))return;
            int u=r.a(x-1),v=r.a(y);
            if(stamped[u][v]==serial||i+k-j>high[r.seq[i]]||low[r.seq[j]]>i)return;
            int b=r.a(x),c=r.a(y-1);
            i64 d=(r.work[k]-r.work[j])*(r.fees[j]-r.fees[i])-
                  (r.work[j]-r.work[i])*(r.fees[k]-r.fees[j]);
            if(r.score.cost+d>budget)return;
            auto change=[&](auto& e){
                return e[head][b]+e[c][tail]+e[u][v]-e[head][tail]-e[u][b]-e[c][v];
            };
            double tax=r.tax+change(surcharge);
            double estimate=base+change(value)-n*unit*d+r.tax-tax;
            double priority=estimate+margin*(reserveBid[u][v]-value[u][v]+surcharge[u][v]);
            if(priority<=best&&estimate<=target)return;
            int idx=0;
            while(idx<size&&(list[idx].u!=u||list[idx].v!=v))idx++;
            if(idx<size&&priority<=list[idx].priority&&estimate<=target)return;
            if(!r.valid(i,j,k))return;
            Mark score{r.score.cost+d,r.score.gain+change(benefit),r.score.risk+change(hazard)};
            if(score.superior(record.score))priority=1e5+n*score.merit();
            else if(priority<=best)return;
            if(idx==size){idx=min(idx,quota-1);size=min(size+1,quota);}
            while(idx&&list[idx-1].priority<priority){list[idx]=list[idx-1];--idx;}
            int hole=h==i?k:h==k?i:i+k-j;
            list[idx]={priority,who,i,j,k,hole,u,v,depth+1,score,tax};
            if(size==quota)best=list[size-1].priority;
        };
        int m=depth?10:16;
        if(h)for(int v:links[head]){
            int i=r.pos[v];
            for(int s=1;s<=L;s++){
                join(i,i+s);
                if(s<=3&&i>h)join(i,h-s);
            }
            if(!--m)break;
        }
        m=depth?10:16;
        if(h<n)for(int v:origins[tail]){
            int i=r.pos[v]+1;
            for(int s=1;s<=L;s++){
                join(i-s,i);
                if(s<=3&&i<h)join(h+s,i);
            }
            if(!--m)break;
        }
        for(int i=1;i<=(depth?12:20);i++){
            for(int b=1;b<=3;b++){
                join(h+i,h+i+b);join(h-i-b,h-i);join(h+i,h-b);
            }
        }
        for(int z=0;z<size;z++)frontier.push(list[z]);
    }
    bool descend(int pos,int depth,int allowance){
        ++serial;
        while(!frontier.empty())frontier.pop();
        nodes[0].init(current);
        target=n*record.score.merit();
        double active=n*current.score.merit()-nodes[0].tax;
        int best=-1;
        stamped[nodes[0].a(pos-1)][nodes[0].a(pos)]=serial;
        propose(0,pos,0,8);
        for(int count=1;count<=allowance&&!frontier.empty()&&now()<deadline;){
            auto pick=frontier.top();frontier.pop();
            auto& mark=stamped[pick.u][pick.v];
            if(mark==serial)continue;
            mark=serial;
            if(pick.priority<active-.205)break;
            int idx=count++;
            auto& q=nodes[idx];q=nodes[pick.origin];
            rotate(q.seq+pick.i,q.seq+pick.j,q.seq+pick.k);
            q.rebuild(pick.i,pick.k);q.score=pick.score;q.tax=pick.tax;
            if(q.score.superior(record.score)){
                Path a(q.seq,q.seq+n);
                current={a,measure(a)};
                if(registerOrder(current))return true;
            }
            double v=n*q.score.merit()-q.tax;
            if(v>active+1e-10){active=v;best=idx;}
            if(pick.depth<depth)propose(idx,pick.hole,pick.depth,5);
        }
        if(best>=0){
            auto& winner=nodes[best];
            Path a(winner.seq,winner.seq+n);
            current={a,measure(a)};
        }
        return false;
    }
    void advance(){
        current=record;
        int age=0;vector<pair<int,int>> history;
        while(now()<deadline){
            auto& q=current.jobs;
            int loc=pick(n+1);
            auto cost=[&](int i){
                if(i<=0||i>=n)return 0.;
                int u=q[i-1],v=q[i];
                return (.043+reserveBid[u][v]-value[u][v])/(1.+26*surcharge[u][v]);
            };
            for(int t=pick(4)?0:9;t;t--){
                int i=1+pick(n-1);if(cost(i)>cost(loc))loc=i;
            }
            if(age&&age%16==0){
                for(int y=0;y<1+age/90;y++){
                    int pos=1+pick(n-1);
                    for(int j=0;j<20;j++){
                        int i=1+pick(n-1);
                        if(cost(i)>cost(pos))pos=i;
                    }
                    int u=q[pos-1],v=q[pos];
                    if(!surcharge[u][v])history.emplace_back(u,v);
                    surcharge[u][v]+=.058;
                    loc=pos;
                }
            }
            bool win=descend(loc,6+pick(6)+min(8,age/40),22+pick(31)+min(28,age/6));
            if(win)age=0;else age++;
            if(age>262||current.score.merit()+.73/n<record.score.merit()||
                 (win&&history.size()>22)){
                age=0;current=record;
                for(auto [u,v]:history)surcharge[u][v]=0;
                history.clear();
            }
        }
    }
} market;
void solve(){
    priceJobs();priceArcs(max(1.,qn+86000.*(n-1)));
    int span=0;
    for(int i=0;i<n;i++)span+=high[i]-low[i];
    for(int v=0;v<8&&now()<.38;v++){
        Order a=construct(v); if(a.jobs.empty())continue;
        registerOrder(a);
        if(n<=1||!span)return;
        if(v<2||!a.score.ok())for(int len:{1,2,1,3,2,4,6})align(a,len,true,.4);
        for(int len:{1,2,3,1,4,2,1,6,3,2,1})align(a,len,false,.4);
    }
    if(record.jobs.empty())return;
    if(span<n*65)lattice.solve();
    if(now()>=deadline)return;
    while(!record.score.ok()&&now()<deadline){
        Order a=construct(1+pick(6));
        for(int j=0;j<12;j++)align(a,1+pick(min(15,n)),true,deadline);
    }
    if(!record.score.ok())return;
    priceArcs(max(1,qn+record.score.gain));auction();
    market.advance();
}
}
int main(){
    using namespace routing;
    if(!readData())return 0;
    solve();
    if(record.jobs.empty())record.jobs=linear;
    for(int i=0;i<n;i++)cout<<record.jobs[i]+1<<(i+1==n?'\n':' ');
}
