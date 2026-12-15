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
// Prefix particles are generated from the empty schedule on each pass.
// A particle's outstanding inversion prices are updated when a task is taken.
using Set=bitset<N>;
constexpr int MaxWidth=3500;
struct Particle{
    Set placed,ready;
    int tip,id;
    i64 tokens,spent;
    double reward;
    uint64_t signature;
    float extra[N];
};
struct Linkage{int from;short u;};
struct Candidate{
    double rank,reward;
    int origin,next;
    uint64_t tag;
};
struct Colony{
    Particle layer[2][MaxWidth];
    Linkage history[N*MaxWidth+1];
    Set allowed[N],lastChance[N],available;
    uint64_t keys[N];
    float paid[N][N],prior[N],path[N][N],weight[N][N];
    vector<Candidate> options;
    unsigned epoch=0,flags[1<<17];
    uint64_t index[1<<17];
    int use[1<<17];
    void setup(){
        for(int i=0;i<n;i++){
            keys[i]=uint64_t(draw())<<32|draw();
            if(incoming[i].empty())available.set(i);
            for(int k=low[i];k<=high[i];k++)allowed[k].set(i);
            lastChance[high[i]].set(i);
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            if(i==j||before[i][j]||after[i][j])continue;
            i64 delta=i64(duration[i])*price[j]-i64(duration[j])*price[i];
            paid[j][i]=n*unit*max(0LL,delta);
            prior[i]+=paid[j][i];
        }
        options.reserve(500000);
    }
    void learn(const Order& a,double amount){
        if(a.jobs.empty())return;
        int t=n;
        for(int i:a.jobs){float& v=path[t][i];v=min(1.,v+amount);t=i;}
    }
    void prices(double factor,double trail){
        double gainScale=1./max(1,qn+record.score.gain);
        for(int i=0;i<=n;i++)for(int j=0;j<n;j++){
            double v=benefit[i][j]*gainScale-2e-6*hazard[i][j];
            double e=i==n?0.:.5*(leftWorth[i]+rightWorth[j]);
            weight[i][j]=float(n*(v-e)+trail*path[i][j]);
            path[i][j]*=factor;
        }
    }
    void build(int width,double costFactor,double noise,double until){
        Particle *s=layer[0],*d=layer[1];
        s[0].placed.reset();s[0].tip=n;s[0].ready=available;s[0].reward=0.;
        s[0].id=0;s[0].signature=0;s[0].spent=offset;s[0].tokens=0;
        copy_n(prior,n,s[0].extra);
        int cnt=1,used=0;
        for(int t=0;t<n;t++){
            if(now()>=until)return;
            options.clear();++epoch;
            for(int k=0;k<cnt;k++){
                auto &u=s[k];
                Set mask=u.ready&allowed[t];
                Set must=lastChance[t]&~u.placed;
                if(must.any()){
                    if(must.count()!=1)continue;
                    mask&=must;
                }
                for(int j=mask._Find_first();j<n;j=mask._Find_next(j)){
                    double v=u.reward+weight[u.tip][j]-costFactor*u.extra[j];
                    double rank=v+noise*(uniform()-.5);
                    uint64_t id=u.signature^keys[j];
                    options.push_back({rank,v,k,j,id^(uint64_t(j+1)*0xb5026f5aa96619e9ULL)});
                }
            }
            if(options.empty())return;
            auto better=[](const Candidate& a,const Candidate& b){return a.rank>b.rank;};
            if(options.size()>size_t(width)*3){
                nth_element(options.begin(),options.begin()+3*width,options.end(),better);
                options.resize(3*width);
            }
            sort(options.begin(),options.end(),better);
            int sz=0;
            for(auto& c:options){
                unsigned h=c.tag&131071;
                while(flags[h]==epoch&&index[h]!=c.tag)h=(h+1)&131071;
                if(flags[h]==epoch)continue;
                flags[h]=epoch;index[h]=c.tag;
                auto& u=s[c.origin];auto& v=d[sz];int j=c.next;
                v.ready=u.ready;v.ready.reset(j);
                v.placed=u.placed;v.placed.set(j);
                for(int x:outgoing[j])if((before[x]&~v.placed).none())v.ready.set(x);
                v.tip=j;v.reward=c.reward;v.signature=u.signature^keys[j];v.id=++used;
                v.tokens=u.tokens+duration[j];v.spent=u.spent+u.tokens*price[j];
                history[used]={u.id,short(j)};
                for(int i=0;i<n;i++)v.extra[i]=u.extra[i]-paid[j][i];
                if(++sz==width)break;
            }
            cnt=sz;swap(d,s);
        }
        Order champion;
        for(int i=0;i<cnt;i++){
            int k=n;Path a(n);
            for(int id=s[i].id;id;id=history[id].from)a[--k]=history[id].u;
            auto v=measure(a);
            if(v.superior(champion.score))champion={move(a),v};
        }
        registerOrder(champion);
        for(int len:{1,2,3,1,5,2,1})if(now()<until)align(champion,len,false,until);
        if(champion.score.ok())learn(champion,.26);
    }
} colony;
void solve(){
    priceJobs(); priceArcs(max(1.,qn+86000.*(n-1)));
    int span=0;
    for(int i=0;i<n;i++)span+=high[i]-low[i];
    for(int k=0;k<5&&now()<.34;k++){
        Order a=construct(k);
        registerOrder(a);
        if(n<=1||!span)return;
        if(k<2||!a.score.ok())for(int l:{1,2,3,1,5})align(a,l,true,.35);
        for(int l:{1,2,4,1,3,2})align(a,l,false,.38);
        if(a.score.ok())colony.learn(a,.23);
    }
    if(record.jobs.empty())return;
    colony.setup();
    priceArcs(max(1,qn+record.score.gain));
    bool narrow=span<65*n;
    int breadth=narrow?2400:180;
    for(int p=0;now()<deadline;p++){
        bool tight=record.score.cost>budget-budget/100;
        double effort=!record.score.ok()?1.e8:tight?1.+pick(4)*.74:.84+.30*uniform();
        int w=p%3==2?breadth:max(32,breadth/3);
        colony.learn(record,.22);
        colony.prices(.72,p?(narrow?.025:.078)*uniform():0.);
        colony.build(w,effort,p?.008+.044*uniform():0.,deadline);
        if(p>4&&n<12)break;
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
