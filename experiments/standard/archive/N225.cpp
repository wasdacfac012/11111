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
// Search a tree of legal schedules. Each tree revisits promising children
// according to an exploration bonus and propagates the best score found.
struct StateNode{
    int a[N],loc[N],tokens[N],fees[N];
    int pivot,depth,parent,visits,options,child[6];
    Mark exact;
    double score,prior,peak,debt;
    void fill(int l,int r){
        for(int i=l;i<r;i++){
            int u=a[i];loc[u]=i;
            tokens[i+1]=tokens[i]+duration[u];fees[i+1]=fees[i]+price[u];
        }
    }
    int at(int i)const{return i<0||i>=n?n:a[i];}
    bool legal(int x,int y,int z)const{
        for(int t=x;t<y;t++){
            int u=a[t];if(high[u]<t+z-y)return false;
            if(y-x<=z-y)for(int j:outgoing[u])if(loc[j]>=y&&loc[j]<z)return false;
        }
        for(int t=y;t<z;t++){
            int u=a[t];if(low[u]>t+x-y)return false;
            if(y-x>z-y)for(int i:incoming[u])if(loc[i]>=x&&loc[i]<y)return false;
        }
        return true;
    }
};
struct TreePolicy{
    struct Action{double expect,fine;int l,r,s,k,u,v;Mark mark;};
    static constexpr int size=410;
    StateNode tree[size];
    unsigned countSeen[N][N],clockId;
    float weight[N][N],reference[N][N],fee[N][N],credit[N][N];
    int next,best,tip,maxLevel;
    double maxScore,scale;
    vector<pair<int,int>> marked;
    void costs(){
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            weight[i][j]=n*edge[i][j];
            reference[i][j]=.5*n*(leftWorth[i]+rightWorth[j]);
        }
    }
    void init(const Order& a,int k){
        auto& node=tree[0];
        copy(a.jobs.begin(),a.jobs.end(),node.a);node.fill(0,n);
        node.pivot=k;node.depth=0;node.parent=-1;
        node.exact=a.score;node.options=-1;node.visits=0;
        node.debt=0;for(int j=1;j<n;j++)node.debt+=fee[node.a[j-1]][node.a[j]];
        node.score=n*a.score.merit()-node.debt;
        node.peak=node.prior=node.score;maxScore=n*record.score.merit();
        best=tip=0;next=1;++clockId;
    }
    void branch(int id){
        StateNode& node=tree[id];
        int k=node.pivot,h=node.depth;
        int limit=h?4:6;
        int l=node.at(k-1),t=node.at(k);
        countSeen[l][t]=clockId;
        Action actions[6];
        int cnt=0;
        double cutoff=tree[0].score-.25;
        auto consider=[&](int a,int b,int c){
            if(a<0||a>=b||b>=c||c>n)return;
            int x=node.a[a],y=node.a[b];
            if(a+c-b>high[x]||low[y]>a)return;
            int i=node.at(a-1),p=node.at(b-1),q=node.at(c-1),j=node.at(c);
            int u=k==a?p:k==b?q:i,v=k==a?j:k==b?x:y;
            if(countSeen[u][v]==clockId)return;
            i64 bill=node.exact.cost+i64(node.tokens[c]-node.tokens[b])*(node.fees[b]-node.fees[a])
               -i64(node.tokens[b]-node.tokens[a])*(node.fees[c]-node.fees[b]);
            if(bill>budget)return;
            auto change=[&](auto &matrix){
                return matrix[i][y]-matrix[i][x]+matrix[p][j]-matrix[p][y]+matrix[q][x]-matrix[q][j];
            };
            double f=node.debt+change(fee);
            double close=node.score+node.debt+change(weight)-f-n*unit*(bill-node.exact.cost);
            double hope=close+scale*(reference[u][v]-weight[u][v])+credit[u][v];
            if(hope<=cutoff)return;
            int at=0;
            while(at<cnt&&(actions[at].u!=u||actions[at].v!=v))++at;
            if(at<cnt&&actions[at].expect>=hope)return;
            if(!node.legal(a,b,c))return;
            Mark w{bill,node.exact.gain+change(benefit),node.exact.risk+change(hazard)};
            if(w.superior(record.score))hope=1e6+n*w.merit();
            if(at==cnt){at=min(at,limit-1);cnt=min(cnt+1,limit);}
            while(at&&actions[at-1].expect<hope){actions[at]=actions[at-1];at--;}
            actions[at]={hope,f,a,b,c,k==a?c:k==c?a:a+c-b,u,v,w};
            if(cnt==limit)cutoff=actions[cnt-1].expect;
        };
        auto forward=[&](int j,int len,int cross){
            if(j<=k)return;
            for(int d=1;d<=len;d++)consider(k,j,j+d);
            for(int d=1;d<=cross;d++)consider(k-d,k,j);
        };
        auto backward=[&](int i,int len,int cross){
            if(i>=k)return;
            for(int d=1;d<=len;d++)consider(i-d,i,k);
            for(int d=1;d<=cross;d++)consider(i,k,k+d);
        };
        int range=h?7:12,v=h?10:16;
        if(k)for(int x:links[l]){forward(node.loc[x],range,3);if(!--v)break;}
        v=h?10:16;
        if(k<n)for(int x:origins[t]){backward(node.loc[x]+1,range,3);if(!--v)break;}
        for(int d=1;d<=(h?12:24);d++){
            forward(k+d,3,2);backward(k-d,3,d>2?2:0);
        }
        node.options=cnt;
        for(int i=0;i<cnt;i++){
            const auto& m=actions[i];int child=next++;
            auto& dst=tree[child];node.child[i]=child;
            copy_n(node.a,n,dst.a);copy_n(node.loc,n,dst.loc);
            copy_n(node.tokens,n+1,dst.tokens);copy_n(node.fees,n+1,dst.fees);
            rotate(dst.a+m.l,dst.a+m.r,dst.a+m.s);
            dst.fill(m.l,m.s);
            dst.exact=m.mark;dst.pivot=m.k;dst.parent=id;dst.depth=h+1;
            dst.options=-1;dst.visits=0;dst.debt=m.fine;
            dst.score=n*m.mark.merit()-m.fine;dst.prior=m.expect;dst.peak=dst.score;
            if(dst.score>tree[tip].score)tip=child;
            if(m.mark.superior(tree[best].exact))best=child;
        }
    }
    int choose(){
        int id=0;
        for(;;){
            auto& s=tree[id];
            if(s.options<0&&s.depth<maxLevel)return id;
            int ix=-1;double opt=-1.e100;
            double bonus=.019*sqrt(double(s.visits+1));
            for(int j=0;j<s.options;j++){
                int ch=s.child[j];auto& v=tree[ch];
                if(!v.options||v.depth>=maxLevel)continue;
                double a=1./(1+v.visits);
                double value=v.prior+clamp(v.peak-v.prior+.034,-.16,.09)*(1.-a)+bonus*a;
                if(value>opt){opt=value;ix=ch;}
            }
            if(ix<0){
                s.options=0;if(!id)return -1;
                id=s.parent;
            }else id=ix;
        }
    }
    void learn(int id){
        auto& v=tree[id];double end=v.score;
        for(int k=0;k<v.options;k++)end=max(end,tree[v.child[k]].score);
        int depth=0;
        while(id>=0){
            auto& s=tree[id];
            s.peak=max(s.peak,end);s.visits++;
            if(depth==2&&s.parent>=0){
                int i=s.at(s.pivot-1),j=s.at(s.pivot);
                float& old=credit[i][j];
                double change=clamp(s.peak-s.prior+.06,-.12,.08);
                old=.89*old+.029*change;
            }
            id=s.parent;depth++;
        }
    }
    Order restore(int id){
        Path q(tree[id].a,tree[id].a+n);return {q,measure(q)};
    }
    void search(){
        costs();int age=0;
        Order current=record;
        while(now()<deadline){
            int k=pick(n+1);
            auto penalty=[&](int i){
                if(!i||i==n)return 0.;
                int u=current.jobs[i-1],v=current.jobs[i];
                return (.042+reference[u][v]-weight[u][v])/(1.+n*.08*fee[u][v]);
            };
            for(int i=pick(3)==0?10:0;i;i--){
                int j=1+pick(n-1);if(penalty(j)>penalty(k))k=j;
            }
            if(age&&age%19==0){
                for(int r=0;r<2+age/88;r++){
                    int x=1+pick(n-1);
                    for(int j=0;j<23;j++){
                        int y=1+pick(n-1);if(penalty(y)>penalty(x))x=y;
                    }
                    int u=current.jobs[x-1],v=current.jobs[x];
                    if(!fee[u][v])marked.emplace_back(u,v);
                    fee[u][v]+=.057;
                }
            }
            init(current,k);maxLevel=6+pick(6)+min(age/36,9);
            scale=.82+.13*uniform();
            int allowance=19+pick(26)+min(30,age/6);
            for(int i=0;i<allowance&&now()<deadline;i++){
                int id=choose();if(id<0)break;
                branch(id);learn(id);
                if(tree[best].exact.superior(record.score))break;
            }
            bool improved=false;
            if(tree[best].exact.superior(record.score)){
                auto o=restore(best);
                if(registerOrder(o)){age=0;current=record;improved=true;}
            }
            if(!improved){
                age++;if(tip)current=restore(tip);
            }
            if(age>330||(improved&&marked.size()>25)||current.score.merit()+.95/n<record.score.merit()){
                for(auto [i,j]:marked)fee[i][j]=0;
                marked.clear();age=0;current=record;
            }
        }
    }
} policy;
void solve(){
    priceJobs();priceArcs(max(1.,qn+84000.*(n-1)));
    int span=0;
    for(int i=0;i<n;i++)span+=high[i]-low[i];
    for(int k=0;k<10&&now()<.38;k++){
        Order a=construct(k);
        if(a.jobs.empty())continue;
        registerOrder(a);
        if(n==1||!span)return;
        if(k<2||!a.score.ok())for(int len:{1,2,1,3,2,5})align(a,len,true,.4);
        for(int len:{1,2,3,4,1,3,2,6,2,1})align(a,len,false,.4);
    }
    if(record.jobs.empty())return;
    if(span<n*65)lattice.solve();
    if(now()>=deadline)return;
    while(!record.score.ok()&&now()<deadline){
        auto b=frugal;align(b,1+pick(min(24,n)),true,deadline);
    }
    if(record.score.ok()&&now()<deadline){
        priceArcs(max(1,qn+record.score.gain));policy.search();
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
