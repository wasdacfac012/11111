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
// A repair region is a list of strips. Only the internal order of each strip
// survives destruction. Its new absolute starting position is a decision.
struct Strip{
    int start,length,first,last,early,late;
    i64 ticks,rate;
    Mask required;
    bool mobile;
};
struct Trace{double value;int prev,next,strip;};
struct Group{Mask todo;int at,head;double rank;};
struct Mix{
    static constexpr int H=1<<18;
    static constexpr int maxPaths=2000000;
    int slot[H],stamp[H],serial=0,used,m;
    Strip p[K+1];
    double arc[K+1][K+1],tax[K][K];
    Mask expiry[N+1];
    Trace tree[maxPaths];
    vector<Group> active,children;
    int index[N];
    // Precompute the additional expense of each pair over its cheaper order.
    // Internal costs and all interactions with jobs outside the region are constant.
    void prepare(const Path& a,const Path& boundary,const bitset<N>& movable,int ahead,
                 double marginal,double pressure){
        int lo=boundary.front(),hi=boundary.back();
        m=int(boundary.size())-1;
        for(int i=0;i<m;i++){
            int l=boundary[i],r=boundary[i+1];
            Strip& b=p[i];
            b={l,r-l,a[l],a[r-1],lo,hi-r+l,0,0,0,movable[l]};
            for(int j=l;j<r;j++){
                int u=a[j];index[u]=i;
                b.early=max(b.early,low[u]-j+l);
                b.late=min(b.late,high[u]-j+l);
                b.rate+=price[u];b.ticks+=duration[u];
            }
        }
        int extL=lo?a[lo-1]:n,extR=hi<n?a[hi]:n;
        p[m].last=extL;p[m].first=extR;
        for(int i=0;i<m;i++){
            auto& b=p[i];
            for(int j=0;j<b.length;j++){
                int u=a[b.start+j];
                for(int v:incoming[u]){
                    int owner=index[v];
                    if(owner>=0&&owner<i)b.required|=Mask(1)<<owner;
                }
            }
        }
        if(ahead>0){
            Path q;
            for(int i=0;i<m;i++)if(!p[i].mobile){
                if(int(q.size())>=ahead){
                    int r=q.size()-ahead;
                    for(int j=0;j<=r;j++)p[i].required|=Mask(1)<<q[j];
                }
                q.push_back(i);
            }
        }
        fill(expiry+lo,expiry+hi+1,0);
        for(int i=0;i<m;i++){
            auto& b=p[i];
            for(Mask req=b.required;req;req&=req-1){
                auto& v=p[__builtin_ctzll(req)];
                b.required|=v.required;
                b.early=max(b.early,v.early+v.length);
            }
        }
        for(int i=m;i--;){
            auto& b=p[i];
            for(Mask req=b.required;req;req&=req-1){
                auto& v=p[__builtin_ctzll(req)];
                v.late=min(v.late,b.late-v.length);
            }
            if(b.late<hi)expiry[max(lo,b.late+1)]|=Mask(1)<<i;
        }
        for(int t=lo+1;t<=hi;t++)expiry[t]|=expiry[t-1];
        for(int i=0;i<=m;i++)for(int j=0;j<=m;j++){
            int x=p[i].last,y=p[j].first;
            arc[i][j]=(benefit[x][y]*marginal-2e-6*hazard[x][y]-
                       .5*(leftWorth[x]+rightWorth[y]))*n;
            if(i<m&&j<m){
                i64 d=p[i].ticks*p[j].rate-p[j].ticks*p[i].rate;
                tax[i][j]=(p[j].required>>i&1)?0:pressure*(n*unit)*max(0LL,d);
            }
        }
        for(int t=lo;t<hi;t++)index[a[t]]=-1;
    }
    Order repair(const Order& src,const Path& boundary,const bitset<N>& movable,
                 int ahead,int width,double pressure,double until){
        if(boundary.size()<3||boundary.size()>K+1||now()>=until)return {};
        const auto& a=src.jobs;
        int lo=boundary.front(),hi=boundary.back();
        prepare(a,boundary,movable,ahead,1./max(1,qn+src.score.gain),pressure);
        active.clear();active.push_back({(Mask(1)<<m)-1,lo,0,0.});
        tree[0]={0.,-1,-1,m};used=1;
        for(int level=0;level<m;level++){
            if(now()>=until)return {};
            children.clear();++serial;
            int counter=0;
            for(auto& g:active){
                if(++counter%128==0&&now()>=until)return {};
                for(Mask v=g.todo;v;v&=v-1){
                    int i=__builtin_ctzll(v);const Strip& b=p[i];
                    if((b.required&g.todo)||g.at<b.early||g.at>b.late)continue;
                    Mask left=g.todo^(Mask(1)<<i);
                    int t=g.at+b.length;
                    if(expiry[t]&left)continue;
                    int prev=-1;double highScore=-1e100;
                    for(int z=g.head;z>=0;z=tree[z].next){
                        double k=tree[z].value+arc[tree[z].strip][i];
                        if(k>highScore){highScore=k;prev=z;}
                    }
                    double penalty=0.;
                    for(Mask s=left;s;s&=s-1)penalty+=tax[i][__builtin_ctzll(s)];
                    double r=highScore-penalty;
                    if(!left)r+=arc[i][m];
                    unsigned h=(left*0xd6e8feb86659fd93ULL)>>(64-18);
                    while(stamp[h]==serial&&children[slot[h]].todo!=left)h=(h+1)&(H-1);
                    if(stamp[h]!=serial){
                        if(children.size()>H/2)return {};
                        stamp[h]=serial;slot[h]=children.size();
                        children.push_back({left,t,-1,r});
                    }
                    Group& dst=children[slot[h]];
                    if(used>=maxPaths)return {};
                    tree[used]={r,prev,dst.head,i};
                    dst.head=used++;dst.rank=max(dst.rank,r);
                }
            }
            if(children.empty())return {};
            if(int(children.size())>width){
                nth_element(children.begin(),children.begin()+width,children.end(),
                      [](const Group& x,const Group& y){return x.rank>y.rank;});
                children.resize(width);
            }
            active.swap(children);
        }
        Path result=a;
        Order answer;
        for(int id=active[0].head;id>=0;id=tree[id].next){
            int at=hi;
            for(int k=id;k>0;k=tree[k].prev){
                auto& b=p[tree[k].strip];
                at-=b.length;
                copy_n(a.begin()+b.start,b.length,result.begin()+at);
            }
            auto score=measure(result);
            if(score.superior(answer.score))answer={result,score};
        }
        return answer;
    }
    Mix(){fill_n(index,N,-1);}
} mix;
// Overlay the two successor matchings, including the virtual return edge.
// Alternating components identify all cuts implicated by a donor connection.
struct Cuts{
    int pos[N],prevSlot[N],component[N],size[N];
    double loss[N];
    Path changed;
    int root(int i){return i==component[i]?i:component[i]=root(component[i]);}
    void rebuild(const Path& a,const Path& donor){
        changed.clear();
        for(int i=0;i<=n;i++){
            int u=i<n?a[i]:n;
            pos[u]=i;prevSlot[i?a[i-1]:n]=i;
            component[i]=i;size[i]=1;
            loss[i]=i==0||i==n?0.:max(0.,n*defect(a[i-1],a[i]));
        }
        if(donor.size()!=a.size())return;
        for(int k=0;k<=n;k++){
            int x=prevSlot[k?donor[k-1]:n],y=pos[k<n?donor[k]:n];
            if(x==y)continue;
            changed.push_back(x);
            int i=root(x),j=root(y);
            if(i!=j){
                if(size[i]<size[j])swap(i,j);
                size[i]+=size[j];component[j]=i;
            }
        }
    }
    int weak(int tries){
        int i=1+pick(n-1);
        while(--tries>0){int j=1+pick(n-1);if(loss[j]>loss[i])i=j;}
        return i;
    }
    int related(const Path& a,int x){
        if(x&&x<n){
            bool rev=pick(2);
            auto& v=rev?origins[a[x]]:links[a[x-1]];
            if(!v.empty()){
                int y=v[pick(min(9,int(v.size())))];return pos[y]+int(rev);
            }
        }
        return pick(n+1);
    }
    // Probe single-strip insertions. A scarce good placement deserves an earlier
    // decision. The final placement will be chosen jointly by the diagram.
    pair<int,double> slot(const Path& a,int l,int r,int regret){
        int h=a[l],t=a[r-1],best=-1;
        double one=-1e50,two=one,three=one;
        i64 len=0,rate=0;
        int lo=0,hi=n-r+l;
        bitset<N> must,avoid;
        for(int i=l;i<r;i++){
            int u=a[i];len+=duration[u];rate+=price[u];
            must|=before[u];avoid|=after[u];
            lo=max(lo,low[u]+l-i);hi=min(hi,high[u]+l-i);
        }
        auto score=[&](int cut,i64 extra){
            int x=cut?a[cut-1]:n,y=cut<n?a[cut]:n;
            double v=edge[x][h]+edge[t][y]-edge[x][y]-unit*extra;
            if(v>one){three=two;two=one;one=v;best=cut;}
            else if(v>two){three=two;two=v;}else three=max(three,v);
        };
        i64 d=0;
        for(int i=r;i<n&&i-r+l<hi;i++){
            int u=a[i];if(avoid[u]||low[u]>i-r+l)break;
            d+=rate*duration[u]-len*price[u];score(i+1,d);
        }
        d=0;
        for(int i=l-1;i>=lo;--i){
            int u=a[i];if(must[u]||high[u]<i+r-l)break;
            d+=len*price[u]-rate*duration[u];score(i,d);
        }
        double gap=one-two+(regret==3?one-three:0.);
        return {best,min(.27,n*gap)};
    }
    Path plan(const Path& a,int mode,int depth,bitset<N>& movable){
        int center=mode==0?pick(n+1):weak(6+pick(14));
        int seed=-1;
        if(mode==3&&!changed.empty()){
            center=changed[pick(changed.size())];
            seed=root(center);
        }
        bitset<N> cut;
        cut.set(0);cut.set(n);cut.set(center);
        if(seed!=-1){
            int offset=pick(changed.size());
            for(int i=0;i<int(changed.size())&&int(cut.count())<depth;i++){
                int j=changed[(offset+i)%changed.size()];
                if(root(j)==seed)cut.set(j);
            }
        }
        int regret=2+pick(2);
        for(int round=0;round<depth/4;round++){
            int select=-1,end=-1,dest=-1;
            double hi=-1e50;
            for(int z=0;z<(mode==0?1:4);z++){
                int i=(round==0&&z==0)?center:mode==1?related(a,center):
                      mode==2?weak(6):mode==3&&!changed.empty()?changed[pick(changed.size())]:pick(n);
                int len=min(n,1+pick(1+pick(7)));
                int l=clamp(i-(pick(2)?len:0),0,n-len),r=l+len;
                auto [best,gap]=slot(a,l,r,regret);
                if(best<0)continue;
                double rank=gap+.45*(loss[l]+loss[r])+.03*uniform();
                if(rank>hi){hi=rank;select=l;end=r;dest=best;}
            }
            if(select>=0){cut.set(select);cut.set(end);cut.set(dest);movable.set(select);}
        }
        for(int i=0;int(cut.count())<depth+1&&i<depth*4;i++){
            int j=mode==1&&i%2==0?related(a,center):mode==2?weak(4):pick(n);
            cut.set(j);
        }
        Path splits;
        for(int i=0;i<=n;i++)if(cut[i])splits.push_back(i);
        return splits;
    }
};
Path every(int left,int right){
    Path p(right-left+1);iota(p.begin(),p.end(),left);return p;
}
void polish(Order& a,double stop,bool compact,int offset){
    int span=min(n,compact?49:22);
    for(int j=0;j<n&&now()<stop;j+=span/2){
        int begin=max(0,min(j+offset,n-span));
        auto b=mix.repair(a,every(begin,begin+span),{},compact?0:7,
                     compact?460:110,1.,min(stop,now()+.042));
        if(b.score.superior(a.score)){a=move(b);registerOrder(a);}
        if(begin+span==n)break;
    }
}
void solve(){
    priceJobs();
    priceArcs(max(1.,qn+86000.*(n-1)));
    int length=0;
    for(int i=0;i<n;i++)length+=high[i]-low[i];
    bool compact=length<n*65;
    vector<Order> pool;
    for(int variant=0;variant<8&&now()<.57;variant++){
        Order a=construct(variant);
        if(a.jobs.empty())continue;
        registerOrder(a);
        if(n==1||length==0)return;
        if(variant<2||!a.score.ok()){
            for(int len:{1,2,1,3,5,1})align(a,len,true,.58);
        }
        if(a.score.ok()){
            for(int len:{1,2,3,1,4,2,1})align(a,len,false,.60);
            pool.push_back(move(a));
        }
    }
    if(record.jobs.empty())return;
    while(!record.score.ok()&&now()<deadline){
        Order a=frugal;
        int span=min(n,24+pick(30)),begin=pick(n-span+1);
        auto b=mix.repair(a,every(begin,begin+span),{},compact?0:10,390,
                          1.e11,min(deadline,now()+.09));
        registerOrder(b);
        align(a,1+pick(min(n,18)),true,deadline);
    }
    if(!record.score.ok())return;
    if(pool.empty())pool.push_back(record);
    priceArcs(max(1,qn+record.score.gain));
    if(n<=16){
        for(int k=0;k<3&&now()<deadline;k++){
            auto b=mix.repair(record,every(0,n),{},0,14000,1.,deadline);
            if(!registerOrder(b))break;
        }
        return;
    }
    auto a=record;
    polish(a,.34,compact,0);
    pool.insert(pool.begin(),record);
    int stale=0,cycle=0;
    double stats[5]={1,1,1,1,1};
    Cuts sampler;
    while(now()<deadline){
        ++cycle;
        int s=cycle%5?0:pick(int(pool.size()));
        if(s==0)pool[s]=record;
        Order &base=pool[s];
        int mate=pick(int(pool.size())-1);mate+=(mate>=s);
        sampler.rebuild(base.jobs,pool[mate].jobs);
        double ticket=uniform()*accumulate(stats,stats+5,0.);
        int op=0;while(op<4&&(ticket-=stats[op])>0)++op;
        int depth=min(n,9+min(16,stale/11)+pick(7)),width=72+pick(42),ahead=0;
        Path split;
        bitset<N> vacant;
        if(op==4||compact){
            int span=min(n,compact?32+pick(29):12+pick(min(41,depth)));
            int l=clamp(sampler.weak(2+pick(9))-pick(span),0,n-span);
            split=every(l,l+span);
            width=compact?225+pick(1300):100+pick(140);
            if(!compact)ahead=pick(3)?6+pick(5):0;
        }else{
            split=sampler.plan(base.jobs,op,depth,vacant);
            ahead=pick(4)?3+pick(5):0;
        }
        double pressure=1.;
        if(base.score.cost>budget-budget/100&&pick(3))pressure=1.3+uniform()*2.2;
        auto trial=mix.repair(base,split,vacant,ahead,width,pressure,min(deadline,now()+.075));
        bool win=registerOrder(trial);
        bool better=trial.score.superior(base.score);
        if(better)base=move(trial);
        stats[op]=.95*stats[op]+.05*(win?5.:better?1.7:.4);
        if(win)stale=0;else ++stale;
        if(stale&&stale%(compact?35:90)==0&&now()<deadline){
            int i=1+pick(int(pool.size())-1);
            auto b=pool[i];
            polish(b,min(deadline,now()+.083),compact,-pick(10));
            pool[i]=b;
            if(b.score.superior(pool[0].score))stale=0;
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
