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
// Chromosomes contain a successor gene and a rank gene per job.
struct Genome{
    Order order;
    int rank[N],follow[N];
    explicit Genome(const Order& a):order(a){
        int last=n;
        for(int j=0;j<n;j++){
            int v=a.jobs[j];rank[v]=j;follow[last]=v;last=v;
        }
        follow[last]=n;rank[n]=n;
    }
    int distance(const Genome& g) const{
        int result=0;
        for(int i=0;i<=n;i++)result+=follow[i]!=g.follow[i];
        return result;
    }
};
// Project a mixed genome onto a feasible release/deadline matching.
// A tight prefix can override an edge inherited from either parent.
Order childOf(const Genome& a,const Genome& b){
    int due[N]={},deg[N];
    bool done[N]={};
    for(int i=0;i<n;i++){++due[high[i]];deg[i]=incoming[i].size();}
    Path result;result.reserve(n);
    int pos=0,last=n,side=pick(2);
    double blend=.18+.64*uniform();
    while(pos<n){
        int ceiling=pos,filled=0;
        while(ceiling<n&&(filled+=due[ceiling])<ceiling-pos+1)ceiling++;
        auto allowed=[&](int i){
            return i<n&&!done[i]&&!deg[i]&&low[i]<=pos&&high[i]<=ceiling;
        };
        if(!pick(14))side^=1;
        int x=a.follow[last],y=b.follow[last],selected=-1;
        int lead=side?y:x,other=side?x:y;
        if(allowed(lead)&&abs((side?b:a).rank[lead]-pos)<32)selected=lead;
        else if(allowed(other)&&abs((side?a:b).rank[other]-pos)<28)selected=other;
        if(selected<0){
            double best=1e100;
            for(int i=0;i<n;i++)if(allowed(i)){
                double value=a.rank[i]+blend*(b.rank[i]-a.rank[i])+n*defect(last,i)*15.+2.*uniform();
                if(value<best)best=value,selected=i;
            }
        }
        if(selected<0)return {};
        done[selected]=true;--due[high[selected]];
        for(int x:outgoing[selected])--deg[x];
        last=selected;result.push_back(selected);++pos;
    }
    return {result,measure(result)};
}
// Fitness improvement by directed rotations. Work and rate prefixes give
// the exact change in the contribution of all displaced jobs in constant time.
struct Rotation{
    Order cur;
    int where[N],successor[N];
    i64 t[N],p[N];
    double value,bonus;
    void refresh(int l,int r){
        for(int i=l;i<r;i++){
            int x=cur.jobs[i];where[x]=i;
            t[i+1]=t[i]+duration[x];p[i+1]=p[i]+price[x];
        }
    }
    bool step(int k,int radius,int count){
        auto& q=cur.jobs;
        auto at=[&](int x){return x<0||x>=n?n:q[x];};
        double best=1.e-13,den=1./max(1,qn+cur.score.gain);
        int A=0,B=0,C=0;
        Mark chosen;
        auto rotateAt=[&](int a,int b,int c){
            if(a<0||a>=b||b>=c||c>n)return;
            int i=at(a-1),x=q[a],j=q[b-1],y=q[b],l=q[c-1],z=at(c);
            if(a<low[y]||c-b+a>high[x]||b-1+c-b>high[j]||c-1-(b-a)<low[l])return;
            i64 delta=(t[c]-t[b])*(p[b]-p[a])-(t[b]-t[a])*(p[c]-p[b]);
            i64 expense=cur.score.cost+delta;
            if(expense>budget&&delta>=0)return;
            auto diff=[&](int h[][N]){
                return h[i][y]+h[j][z]+h[l][x]-h[i][x]-h[j][y]-h[l][z];
            };
            int g=diff(benefit),r=diff(hazard);
            double change=-delta*unit-r*2.e-6;
            int holes=(successor[i]==x)+(successor[j]==y)+(successor[l]==z)
                     -(successor[i]==y)-(successor[j]==z)-(successor[l]==x);
            change+=bonus*holes;
            if(cur.score.ok()){
                if(change+g*den<=best)return;
                change+=log1p(g*den);
            }else change=-delta*unit;
            if(change<=best)return;
            for(int k=a;k<b;k++){
                int u=q[k];
                if(k+c-b>high[u])return;
                for(int v:outgoing[u])if(where[v]>=b&&where[v]<c)return;
            }
            for(int k=b;k<c;k++)if(k+a-b<low[q[k]])return;
            best=change;A=a;B=b;C=c;
            chosen={expense,cur.score.gain+g,cur.score.risk+r};
        };
        auto pairUp=[&](int h,int depth){
            if(h<0||h>n||h==k)return;
            int i=min(k,h),j=max(k,h);
            for(int s=1;s<=depth;s++){
                rotateAt(i,j,j+s);rotateAt(i-s,i,j);
                if(s<j-i){rotateAt(i,i+s,j);if(2*s<j-i)rotateAt(i,j-s,j);}
            }
        };
        if(k){
            int r=count;
            for(int v:links[q[k-1]]){pairUp(where[v],radius);if(!--r)break;}
        }
        if(k<n){
            int r=count;
            for(int v:origins[q[k]]){pairUp(where[v]+1,radius);if(!--r)break;}
        }
        for(int d=1;d<=9;d++)pairUp(k+d,3);
        if(!C)return false;
        rotate(q.begin()+A,q.begin()+B,q.begin()+C);
        refresh(A,C);
        cur.score=chosen;
        registerOrder(cur);
        return true;
    }
    Order improve(Order from,int sweeps,double mutate){
        cur=move(from);
        if(cur.score.cost==impossible)return {};
        t[0]=p[0]=0;
        refresh(0,n);
        for(int j=0;j<=n;j++)successor[j?cur.jobs[j-1]:n]=j<n?cur.jobs[j]:n;
        Path perm(n+1);iota(perm.begin(),perm.end(),0);
        for(int z=0;z<sweeps&&now()<deadline;z++){
            bonus=z==0?mutate/n:0.;
            for(int i=n;i;i--)swap(perm[i],perm[pick(i+1)]);
            int win=0;
            for(int j=0;j<=n;j++){
                if(!(j&15)&&now()>deadline)break;
                win+=step(perm[j],z%3==0?3:6,z%2?9:5);
            }
            if(!win&&!bonus&&z>1)break;
        }
        auto v=measure(cur.jobs);
        return {move(cur.jobs),v};
    }
} rotation;
// Maintain distinct families and replace close relatives before isolated ones.
struct Population{
    vector<Genome> pool;
    int select(){
        int i=pick(pool.size()),j=pick(pool.size());
        return pool[i].order.score.superior(pool[j].order.score)?i:j;
    }
    bool admit(Order a){
        if(a.jobs.empty())return false;
        a.score=measure(a.jobs);
        if(a.score.cost==impossible||(!a.score.ok()&&record.score.ok()))return false;
        registerOrder(a);
        Genome newcomer(a);
        int k=-1,dist=n+2;
        for(int i=0;i<int(pool.size());i++){
            int delta=pool[i].distance(newcomer);
            if(delta<dist)dist=delta,k=i;
        }
        if(k>=0&&dist<=max(4,n/16)){
            if(!a.score.superior(pool[k].order.score))return false;
            pool[k]=move(newcomer);
            return true;
        }
        pool.push_back(move(newcomer));
        if(pool.size()<=13)return true;
        double scores[16]={};
        int reject=0;
        for(int i=0;i<int(pool.size());i++){
            int best=n+1,second=best;
            for(int j=0;j<int(pool.size());j++)if(i!=j){
                int d=pool[i].distance(pool[j]);
                if(d<best){second=best;best=d;}else if(d<second)second=d;
                scores[i]+=pool[j].order.score.superior(pool[i].order.score);
            }
            if(scores[i]>0)scores[i]+=4.5*(1.-(best+second)*.5/n);
            if(scores[i]>scores[reject])reject=i;
        }
        bool in=reject!=int(pool.size())-1;
        if(in)pool[reject]=move(pool.back());
        pool.pop_back();return in;
    }
};
void solve(){
    priceJobs();priceArcs(max(1.,qn+86000.*(n-1)));
    Population evo;
    for(int k=0;k<15&&now()<.62;k++){
        Order a=construct(k);
        if(a.jobs.empty())continue;
        registerOrder(a);
        if(n<=1)return;
        if(k<=1||!a.score.ok())for(int len:{1,2,1,3,5,2})align(a,len,true,.64);
        if(!k)priceArcs(max(1,qn+a.score.gain));
        evo.admit(rotation.improve(move(a),6,0.));
    }
    if(record.jobs.empty())return;
    evo.admit(record);priceArcs(max(1,qn+record.score.gain));
    for(int it=0,stale=0;now()<deadline;it++){
        int i=evo.select(),j=evo.select();
        if(i==j)j=pick(evo.pool.size());
        Mark prev=record.score;
        Order a;
        if(it%6==0||i==j)a=record;
        else if(it%19==0)a=construct(3+pick(17));
        else a=childOf(evo.pool[i],evo.pool[j]);
        if(a.jobs.empty())continue;
        double cost=(i==j||it%6==0)?.026+.044*uniform():.016*uniform();
        if(!a.score.ok())for(int len:{1,2,3})align(a,len,true,deadline);
        evo.admit(rotation.improve(move(a),4+pick(4),cost));
        if(record.score.superior(prev)){stale=0;evo.admit(record);}
        else if(++stale>47){
            stale=0;
            evo.pool.clear();evo.admit(record);
            for(int k=0;k<4&&now()<deadline;k++)evo.admit(rotation.improve(construct(4+k),4,0.));
        }
        if(n<10&&it>60)break;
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
