// Build a restricted ideal DAG from minimum possible cost of reversing
// each Smith pair. No fixed rank-distance cut is used.
namespace weighted {
using namespace routing;
using Mask=bitset<Max>;
struct Stop{};
struct Node{
    Mask used,ready;
    uint64_t hash=0;
    I64 tokens=0;
    int from=0,to=0,parent=-1;
};
struct Edge{I64 cost;int to,job;};
struct Value{
    double score=-1e90;
    I64 bill=0;
    int arg=-1;
};
struct Model{
    I64 forced[Max][Max]{};
    I64 smithLower=0,chosen=0;
    I64 unconstrainedCost=-1;
    uint64_t salt[Max];
    Seq base,answer;
    Mask earlier[Max],freeWith[Max],past[Max];
    Seq effects[Max];
    Mask near[Max];
    double end,best=-1e90,H=1.,wRisk,price=0;
    vector<Node> nodes;
    vector<Edge> edges;
    vector<Value> value;
    long long count=0,estimate=0,steps=0,passes=0,feasible=0,turns=0;
    int bound;
    void check(){if(sec()>end)throw Stop();}
    void prices(){
        Seq order=topo;
        stable_sort(order.begin(),order.end(),[](int x,int y){return flip(job[x],job[y])>0;});
        I64 tok=0;
        smithLower=fixedBill;
        for(int i:order)smithLower+=tok*job[i].fee,tok+=job[i].tok;
        for(int t=0;t<n;t++)for(int z=t+1;z<n;z++){
            int i=order[t],j=order[z];
            I64 s=flip(job[i],job[j]);
            for(int k=t+1;k<z;++k)s+=min(flip(job[i],job[order[k]]),flip(job[order[k]],job[j]));
            forced[i][j]=forced[j][i]=s;
        }
    }
    void enumerate(Mask rem,int size){
        for(int x=rem._Find_first();x<n;x=rem._Find_next(x)){
            ++count;estimate+=size;
            if(estimate>bound)return;
            enumerate(rem&freeWith[x],size+1);
            if(estimate>bound)return;
        }
    }
    bool ordering(I64 maxDelta){
        check();Mask all;
        for(int i=0;i<n;i++){
            int x=base[i];
            earlier[x]=preds[x];
            for(int j=i-1;j>=0;--j){
                int y=base[j];
                if(forced[x][y]>maxDelta||Hi[y]<=Lo[x]||earlier[x][y]){
                    earlier[x]|=earlier[y];
                    earlier[x].set(y);
                }
            }
            all.set(x);
        }
        for(int i=0;i<n;i++){
            freeWith[i].reset();
            for(int j=i+1;j<n;j++)if(!earlier[i][j]&&!earlier[j][i])freeWith[i].set(j);
        }
        estimate=count=0;
        enumerate(all,1);
        return estimate<=bound;
    }
    void normalize(){
        // A local cost unit is the reversal cost to the ceil(log2 n)-th
        // closest task. Each pair is rescaled using both units.
        I64 scale[Max];
        for(int i=0;i<n;i++){
            auto v=vector<I64>(forced[i],forced[i]+n);
            sort(v.begin(),v.end());
            scale[i]=max(1LL,v[min(n-1,int(ceil(log2(max(2,n)))))]);
        }
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            double d=forced[i][j]*1.e6/sqrt(double(scale[i])*scale[j]);
            forced[i][j]=forced[j][i]=llround(min(1.e17,d));
        }
    }
    void prepare(int lim){
        bound=lim;
        vector<I64> scale{-1};
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)scale.push_back(forced[i][j]);
        sort(scale.begin(),scale.end());
        scale.erase(unique(scale.begin(),scale.end()),scale.end());
        int low=0,high=int(scale.size());
        while(low+1<high){
            int mid=(low+high)/2;
            if(ordering(scale[mid]))low=mid;else high=mid;
        }
        chosen=scale[low];
        if(!ordering(chosen))throw Stop();
    }
    void graph(){
        mt19937_64 rng(831135);
        for(int i=0;i<n;i++)salt[i]=rng();
        for(int i=0;i<n;i++)effects[i].clear(),past[i].reset();
        Node first;
        for(int i=0;i<n;i++){
            int x=base[i];Mask covered;
            if(earlier[x].none())first.ready.set(x);
            for(int j=i-1;j>=0;j--){
                int y=base[j];
                if(earlier[x][y]&&!covered[y]){
                    effects[y].push_back(x);covered|=earlier[y];
                }
            }
            for(int j=Hi[i];j<n;j++)past[j].set(i);
        }
        vector<Node>().swap(nodes);nodes.reserve(count+1);
        vector<Edge>().swap(edges);edges.reserve(estimate+1);
        nodes.push_back(first);edges.push_back({0,0,n});
        unordered_map<uint64_t,int> table;
        table.reserve(count+1);
        for(int i=0;i<int(nodes.size());++i){
            if((i&1023)==0)check();
            Node& v=nodes[i];
            int depth=v.used.count();
            v.from=edges.size();
            for(int x=v.ready._Find_first();x<n;x=v.ready._Find_next(x)){
                if(Lo[x]>depth||Hi[x]<depth)continue;
                Mask used=v.used;used.set(x);
                if((past[depth]&~used).any())continue;
                uint64_t h=v.hash^salt[x];
                auto pos=table.try_emplace(h,-1).first;
                int dest=pos->second;
                while(dest>=0&&nodes[dest].used!=used)dest=nodes[dest].parent;
                if(dest<0){
                    Node z;
                    z.parent=pos->second;dest=pos->second=nodes.size();
                    z.used=used;z.hash=h;z.tokens=v.tokens+job[x].tok;
                    z.ready=v.ready;z.ready.reset(x);
                    for(int y:effects[x])if((earlier[y]&~used).none())z.ready.set(y);
                    if(int(nodes.size())>count)throw logic_error("antichain count");
                    nodes.push_back(z);
                }
                edges.push_back({v.tokens*job[x].fee,dest,x});
            }
            v.to=edges.size();
        }
        if(int(edges.size())>estimate+1)throw logic_error("incoming count");
        value.resize(edges.size());
        for(auto e:edges)turns+=nodes[e.to].to-nodes[e.to].from;
    }
    double score(const Sol& s)const{
        return log(max(1.,double(Q+s.arcs.gain)))-s.arcs.risk/500000.-s.bill*invB;
    }
    void accept(const Seq& p){
        auto s=eval(p);if(s.bill>capB)return;
        ++feasible;
        if(score(s)>best)best=score(s),answer=p;
    }
    I64 pricePath(double mu){
        check();++passes;
        double w=H*invB*mu;
        for(int i=int(edges.size())-1;i>=0;i--){
            int x=edges[i].job;
            auto& v=nodes[edges[i].to];
            Value z;
            if(v.from==v.to){
                if(int(v.used.count())==n)z.score=0;
            }else{
                for(int j=v.from;j<v.to;j++){
                    Link add=arc[x][edges[j].job];
                    double val=value[j].score+add.gain-wRisk*add.risk;
                    if(val>z.score)z={val,value[j].bill,j};
                }
            }
            z.bill+=edges[i].cost;
            z.score-=w*edges[i].cost;
            value[i]=z;
        }
        steps+=turns;
        auto s=value[0];
        if(s.score<-1e80)throw Stop();
        if(s.bill+fixedBill<=capB){
            Seq p;
            for(int i=s.arg;i>=0;i=value[i].arg)p.push_back(edges[i].job);
            auto real=eval(p);
            if(real.bill!=s.bill+fixedBill||int(p.size())!=n)throw runtime_error("bill or route mismatch");
            accept(p);
        }
        return s.bill+fixedBill;
    }
    void adapt(){
        wRisk=H/500000.;
        double low=1,high=1;
        if(pricePath(low)>capB){
            high=2;
            while(pricePath(high)>capB&&high<65536)low=high,high*=2;
            for(int round=0;round<13;round++){
                double mid=(low+high)*.5;
                if(pricePath(mid)>capB)low=mid;
                else high=mid;
            }
        }
        price=high;pricePath(high);
    }
    // Maximize the first tangent with the original bill term only.
    // Lexicographically minimize the bill among all maximizers.
    // The additional multiplier is zero and H must be a positive integer.
    I64 exactFirst(){
        using J=__int128_t;
        check();++passes;
        I64 h=I64(H);
        if(h<=0||double(h)!=H)throw logic_error("nonintegral tangent");
        const J neg=-(J(1)<<120),base=J(500000)*h;
        vector<J> val(edges.size(),neg);
        for(int i=int(edges.size())-1;i>=0;i--){
            if((i&8191)==0)check();
            int x=edges[i].job;
            const auto& node=nodes[edges[i].to];
            J best=neg;int next=-1;I64 cost=0;
            if(node.from==node.to&&int(node.used.count())==n)best=0;
            for(int j=node.from;j<node.to;j++){
                if(val[j]==neg)continue;
                Link a=arc[x][edges[j].job];
                J gain=J(capB)*(500000LL*a.gain-h*a.risk);
                J z=val[j]+gain;
                if(z>best||(z==best&&value[j].bill<cost)){
                    best=z;cost=value[j].bill;next=j;
                }
            }
            if(best==neg)continue;
            val[i]=best-base*edges[i].cost;
            value[i].bill=cost+edges[i].cost;
            value[i].arg=next;
        }
        steps+=turns;
        if(val[0]==neg)throw Stop();
        value[0].score=double(val[0])/(500000.*capB);
        I64 real=value[0].bill+fixedBill;
        if(real<=capB){
            Seq p;
            for(int i=value[0].arg;i>=0;i=value[i].arg)p.push_back(edges[i].job);
            if(eval(p).bill!=real)throw logic_error("exact first bill mismatch");
            accept(p);
        }
        return real;
    }
    void bundle(bool exact=false){
        wRisk=H/500000.;
        auto s=eval(answer);
        double unit=H*invB;
        I64 a=s.bill,b=exact?exactFirst():pricePath(1);
        unconstrainedCost=b;
        price=1;
        if(b<=capB)return;
        double X=s.arcs.gain-wRisk*s.arcs.risk;
        double Y=value[0].score+(b-fixedBill)*unit;
        for(int k=0;k<15&&a<b;k++){
            double u=max(unit,(Y-X)/(b-a));
            double mu=u/unit;
            I64 c=pricePath(mu);
            price=mu;
            double Z=value[0].score+(c-fixedBill)*u;
            if(Z-X-u*(c-a)<1e-5)break;
            if(c<=capB)a=c,X=Z;
            else b=c,Y=Z;
        }
    }
    void solve(const Seq& parent,double limit,int capacity,bool local=false){
        end=limit;base=parent;
        if(int(parent.size())!=n)throw logic_error("bad parent");
        accept(parent);if(answer.empty())throw logic_error("invalid parent");
        try{
            prices();if(local)normalize();prepare(capacity);graph();
            H=max(1,Q+eval(base).arcs.gain);
            bundle();
        }catch(Stop&){}
    }
};
}


// Unordered binary partition chart on intervals of a legal route.
// The directed link, precedence, window and cross-bill changes are exact.
// Filtering by the scalar merit function is heuristic.
namespace restore {
using namespace routing;
struct Label{
    I64 bill;
    Link delta;
    int left,right;
    short first,last,lo,hi;
};
struct Proposal{
    Label x;
    double merit;
    bool operator<(const Proposal& y)const{return merit>y.merit;}
};
struct Range{int start=0,count=0;};
struct Expired{};
struct Chart{
    mt19937_64 rng;
    int loc[Max],cross[Max][Max];
    Load sums[Max];
    Range cell[Max][Max];
    Seq p,next;
    Sol current;
    double q0,wBill,wRisk,timeLimit,record,incident;
    int mode,width;
    long long expansions=0,composed=0,alternative=0,saved=0,charts=0,changes=0;
    long long maxKept=0;
    vector<Label> bank;
    vector<Proposal> offers;
    explicit Chart(uint64_t seed):rng(seed){}
    void updateParent(const Seq& base){
        p=base;next=base;
        current=eval(base);
        if(current.bill>capB)throw runtime_error("bad parent");
        q0=Q+current.arcs.gain;
        wRisk=q0/500000.;
        sums[0]={};
        for(int a=0;a<n;++a)loc[p[a]]=a,sums[a+1]=sums[a]+job[p[a]];
        // cross[k][r] = latest rank below k pointing into [k,r).
        // It suffices to account for direct edges across a contiguous cut.
        for(int k=1;k<n;k++){
            int latest=-1;
            for(int t=k;t<n;t++){
                for(int u:pre[p[t]])if(loc[u]<k)latest=max(latest,loc[u]);
                cross[k][t+1]=latest;
            }
        }
    }
    int leaf(int a,int b)const{return -1-a*Max-b;}
    void restoreOne(int id){
        if(id>=0){
            const auto& y=bank[id];
            restoreOne(y.left);restoreOne(y.right);
        }else{
            int a=(-1-id)/Max,b=(-1-id)%Max;
            next.insert(next.end(),p.begin()+a,p.begin()+b);
        }
    }
    void restoreBoth(const Label& x,int a,int b){
        next.assign(p.begin(),p.begin()+a);
        restoreOne(x.left);restoreOne(x.right);
        next.insert(next.end(),p.begin()+b,p.end());
    }
// Internal methods of Chart. Replacements [a,b) must leave one unchanged task
// before the next replacement, which makes all cross-boundary deltas additive.
struct Move {
    Label x;
    Link change;
    int a,b,to;
    double value;
};
struct Line {
    double value;
    I64 bill;
    Link delta;
};
struct Path {
    Line data;
    int parent,id;
};
vector<Move> moves;
vector<int> out[Max];
Line suffix[Max];
int choice[Max];
I64 minimum[Max];
int lowerGain[Max],upperGain[Max];
bool collect=false;
long long combinations=0,totalMoves=0,packingGain=0,packedActions=0;
void append(const Label& x,int a,int b,Link border){
    if(moves.size()>=250000||p[a]==x.first||p[b-1]==x.last)return;
    Link change=x.delta+border;
    if(x.bill>=0&&change.gain<=0&&change.risk>=0)return;
    moves.push_back({x,change,a,b,min(n,b+1),change.gain-wRisk*change.risk-q0*x.bill*invB});
}
double logscore(const Line& u){
    return log1p(u.delta.gain/q0)-u.delta.risk/500000.-u.bill*invB;
}
void materialize(Seq ids,const Line& u){
    if(current.bill+u.bill>capB||logscore(u)<=record+1e-14)return;
    record=logscore(u);++packingGain;
    next.clear();int t=0;
    for(int id:ids){
        auto& m=moves[id];
        next.insert(next.end(),p.begin()+t,p.begin()+m.a);
        restoreOne(m.x.left);restoreOne(m.x.right);
        t=m.b;
    }
    next.insert(next.end(),p.begin()+t,p.end());
    packedActions+=ids.size();
}
double lag(double mu,const Line& u){return u.value-mu*u.bill;}
I64 optimize(double mu){
    suffix[n]={};
    for(int i=n-1;i>=0;--i){
        auto& best=suffix[i];
        best=suffix[i+1];choice[i]=-1;
        for(int j:out[i]){
            const auto& m=moves[j];const auto& z=suffix[m.to];
            Line v{m.value+z.value,m.x.bill+z.bill,m.change+z.delta};
            if(lag(mu,v)>lag(mu,best))best=v,choice[i]=j;
        }
    }
    if(suffix[0].bill+current.bill<=capB&&logscore(suffix[0])>record){
        Seq ids;
        for(int i=0;i<n;){
            int j=choice[i];
            if(j<0){++i;continue;}
            ids.push_back(j);i=moves[j].to;
        }
        materialize(ids,suffix[0]);
    }
    return suffix[0].bill;
}
double packingPrice=0;
void pack(){
    if(moves.empty()||q0<=0)return;
    for(int i=0;i<n;++i)out[i].clear();
    sort(moves.begin(),moves.end(),[](const Move& i,const Move& j){
        return tie(i.a,i.b,i.change.gain,i.change.risk,i.x.bill)
             < tie(j.a,j.b,j.change.gain,j.change.risk,j.x.bill);
    });
    moves.erase(unique(moves.begin(),moves.end(),[](const Move& i,const Move& j){
        return tie(i.a,i.b,i.change.gain,i.change.risk,i.x.bill)
            == tie(j.a,j.b,j.change.gain,j.change.risk,j.x.bill);
    }),moves.end());
    totalMoves+=moves.size();
    for(int i=0;i<int(moves.size());++i)out[moves[i].a].push_back(i);
    I64 allowance=capB-current.bill;
    double l=0,h=q0*invB;
    if(optimize(0)>allowance){
        while(optimize(h)>allowance){
            l=h;h*=2;
            if(sec()>timeLimit)throw Expired();
        }
        for(int rep=0;rep<18;++rep){
            if(optimize((l+h)*.5)>allowance)l=(l+h)*.5;else h=(l+h)*.5;
            if(sec()>timeLimit)throw Expired();
        }
    }else h=0;
    optimize(h);packingPrice=h;
    // Exact suffix minimum bill; the gain interval is conservative.
    minimum[n]=lowerGain[n]=upperGain[n]=0;
    for(int i=n-1;i>=0;--i){
        minimum[i]=minimum[i+1];lowerGain[i]=lowerGain[i+1];upperGain[i]=upperGain[i+1];
        for(int j:out[i]){
            const auto& m=moves[j];
            minimum[i]=min(minimum[i],minimum[m.to]+m.x.bill);
            lowerGain[i]=min(lowerGain[i],lowerGain[m.to]+m.change.gain);
            upperGain[i]=max(upperGain[i],upperGain[m.to]+m.change.gain);
        }
    }
    vector<Path> accepted;
    vector<vector<Path>> pool(n+1);
    pool[0].push_back({{},-1,-1});
    int queued=1;
    for(int i=0;i<=n;++i){
        if(queued>350000||sec()>timeLimit)throw Expired();
        auto& row=pool[i];
        sort(row.begin(),row.end(),[](const Path& a,const Path& b){
            if(a.data.bill!=b.data.bill)return a.data.bill<b.data.bill;
            return a.data.value>b.data.value;
        });
        queued-=row.size();
        // For any suffix gain, log score differences of two labels are
        // monotone in that gain. Compare at both endpoints.
        map<double,double> alive;
        vector<Path> kept;
        for(const auto& x:row){
            auto v=x.data;
            double reg=v.delta.risk/500000.+v.bill*invB;
            double lo=log(max(1e-9,q0+v.delta.gain+lowerGain[i]))-reg;
            double hi=log(max(1e-9,q0+v.delta.gain+upperGain[i]))-reg;
            auto at=alive.lower_bound(lo);
            if(at!=alive.end()&&at->second>=hi)continue;
            while(at!=alive.begin()&&prev(at)->second<=hi)alive.erase(prev(at));
            alive[lo]=hi;
            kept.push_back(x);
        }
        vector<Path>().swap(row);
        if(i==n){
            for(auto& x:kept)if(logscore(x.data)>record+1e-14){
                Seq ids;
                for(Path z=x;z.parent>=0;z=accepted[z.parent])if(z.id>=0)ids.push_back(z.id);
                reverse(ids.begin(),ids.end());
                materialize(ids,x.data);
            }
            break;
        }
        if(kept.size()>192){
            auto cmp=[&](const Path& x,const Path& y){return lag(h,x.data)>lag(h,y.data);};
            nth_element(kept.begin(),kept.begin()+192,kept.end(),cmp);
            kept.resize(192);
        }
        for(const auto& x:kept){
            int parent=accepted.size();accepted.push_back(x);
            auto add=[&](int to,int id,Line v){
                if(v.bill+minimum[to]>allowance)return;
                if(lag(h,v)+lag(h,suffix[to])+h*allowance+1e-6<q0*record)return;
                pool[to].push_back({v,parent,id});++queued;
            };
            add(i+1,-1,x.data);
            for(int id:out[i]){
                ++combinations;
                const auto& m=moves[id];
                add(m.to,id,{x.data.value+m.value,x.data.bill+m.x.bill,x.data.delta+m.change});
            }
            if(queued>350000)throw Expired();
        }
    }
}

    void submit(const Label& x,int a,int b){
        int left=a?p[a-1]:n,right=b<n?p[b]:n;
        Link border=arc[left][x.first]+arc[x.last][right]-arc[left][p[a]]-arc[p[b-1]][right];
        double merit=x.delta.gain-wRisk*x.delta.risk-wBill*x.bill;
        // Every proposed interval is also a complete candidate when put
        // back into the parent at the same rank.
        if(collect&&x.lo<=a&&a<=x.hi)append(x,a,b,border);
        if(q0>0&&x.lo<=a&&a<=x.hi&&current.bill+x.bill<=capB){
            Link z=x.delta+border;
            double relative=z.gain/max(1.,q0),extra=z.risk/500000.+x.bill*invB;
            if(relative-extra>record){
                double gain=log1p(relative)-extra;
                if(gain>record+1e-14){
                    record=gain;
                    restoreBoth(x,a,b);
                    ++saved;
                }
            }
        }
        merit+=incident*(border.gain-wRisk*border.risk);
        offers.push_back({x,merit});
    }
    void pairLabels(Range A,Range B,int lenA,int a,int b,int k,I64 added){
        Link old=arc[p[k-1]][p[k]];
        for(int i=A.start;i<A.start+A.count;++i){
            const Label& x=bank[i];
            for(int j=B.start;j<B.start+B.count;++j){
                const Label& y=bank[j];
                ++expansions;
                int lo=max(int(x.lo),y.lo-lenA),hi=min(int(x.hi),y.hi-lenA);
                if(lo>hi)continue;
                ++composed;
                submit({x.bill+y.bill+added,x.delta+y.delta+arc[x.last][y.first]-old,
                        i,j,x.first,y.last,short(lo),short(hi)},a,b);
            }
        }
    }
    Range visit(int a,int b){
        auto& q=cell[a][b];
        if(q.count)return q;
        if((++alternative&255)==0&&sec()>timeLimit)throw Expired();
        int len=b-a,split[Max],m=0;
        auto add=[&](int k){
            if(k<=a||k>=b)return;
            for(int i=0;i<m;++i)if(k==split[i])return;
            split[m++]=k;
        };
        if(len<=5||mode==4||mode==5){
            for(int k=a+1;k<b;k++)add(k);
        }else{
            if(mode==2||mode==3)add(a+1),add(b-1);
            int pad=len/5;
            if(mode==0||mode==3){
                int pos=a+1+int(rng()%(len-1));
                add(pos);
            }else{
                for(int rep=0;rep<(mode==1?3:1);++rep)
                    add(a+pad+1+rng()%(len-2*pad-1));
            }
        }
        for(int z=0;z<m;z++)visit(a,split[z]),visit(split[z],b);
        offers.clear();
        for(int z=0;z<m;++z){
            int k=split[z];
            auto A=cell[a][k],B=cell[k][b];
            pairLabels(A,B,k-a,a,b,k,0);
            if(cross[k][b]<a){
                Load u=sums[k]-sums[a],v=sums[b]-sums[k];
                I64 diff=v.tok*u.fee-u.tok*v.fee;
                pairLabels(B,A,b-k,a,b,k,diff);
            }
        }
        // The unchanged fragment is retained even if its scalar value is poor.
        int lo=0,hi=n-len;
        for(int j=a;j<b;++j){
            lo=max(lo,Lo[p[j]]-j+a);
            hi=min(hi,Hi[p[j]]-j+a);
        }
        q=Range{int(bank.size()),1};
        bank.push_back({0,{},leaf(a,b),leaf(b,b),short(p[a]),short(p[b-1]),short(lo),short(hi)});
        for(int start=0;start<int(offers.size())&&q.count<width;){
            int end=min<int>(offers.size(),start+2*width);
            if(end<int(offers.size()))nth_element(offers.begin()+start,offers.begin()+end,offers.end());
            sort(offers.begin()+start,offers.begin()+end);
            for(int j=start;j<end&&q.count<width;++j){
                auto& x=offers[j].x;
                bool seen=false;
                for(int i=q.start;i<q.start+q.count;++i){
                    auto& y=bank[i];
                    if(x.first!=y.first||x.last!=y.last)continue;
                    if(x.bill==y.bill&&x.delta.gain==y.delta.gain&&x.delta.risk==y.delta.risk&&x.lo==y.lo&&x.hi==y.hi){seen=true;break;}
                    if(mode!=4&&x.lo>=y.lo&&x.hi<=y.hi&&x.bill>=y.bill&&x.delta.gain<=y.delta.gain&&x.delta.risk>=y.delta.risk){seen=true;break;}
                }
                if(!seen)bank.push_back(x),++q.count;
            }
            start=end;
        }
        maxKept=max(maxKept,(long long)bank.size());
        return q;
    }
    void run(const Seq& input,double until,int forced=-1){
        timeLimit=until;
        updateParent(input);
        bank.reserve(min<int>(n*(n+1)*6+2000,1800000));
        for(long long iter=0;sec()<until;iter++){
            double rate=1.;
            if(current.bill*invB>.999){
                static double x[]={6.,26.,130.,1.};
                rate=x[iter%4];
            }
            if(forced==4)rate=1;
            wBill=q0*rate*invB;
            incident=iter%3==1?.7:iter%3==2?.1:.35;
            record=0;
            mode=forced>=0?forced:int(iter%4);
            width=mode==4?100000:mode==0?12:mode==1?10:6;
            collect=mode==5; 
            if(collect){
                width=8;
                if(iter&&packingPrice>0)wBill=q0*invB+packingPrice;
            }
            moves.clear();
            for(auto& row:cell)fill_n(row,Max,Range{});
            bank.clear();++charts;
            bool timeout=false;
            try{
                if(collect){
                    int span=8+int(iter%3)*2;
                    for(int a=0;a<n;a++)visit(a,min(n,a+span));
                    pack();
                }else visit(0,n);
            }catch(Expired&){timeout=true;}
            if(record>0){
                auto v=eval(next);
                if(v.bill>capB)throw logic_error("invalid chart recovery");
                double actual=log((Q+v.arcs.gain)/max(q0,1.))-(v.arcs.risk-current.arcs.risk)/500000.-(v.bill-current.bill)*invB;
                if(abs(actual-record)>1e-9)throw logic_error("chart score mismatch");
                ++changes;Seq x=next;updateParent(x);
            }
            if(timeout||mode==4)break;
        }
    }
};
}


namespace dag {
// The best feasible proposal across both order projections is retained.
// A positive shadow price is inferred only from an actual budget violation
// by the unpenalized optimum, never from a floating-point price threshold.
bool measured=false, pressure=false, fallback=false;

using namespace routing;
using Mask=bitset<Max>;
Seq seed(){
    Seq order=topo;
    stable_sort(order.begin(),order.end(),[](int i,int j){return flip(job[i],job[j])>0;});
    Mask used;Seq p;
    for(int t=0;t<n;++t){
        int count[Max]={},deadline=n-1;
        for(int j=0;j<n;++j)if(!used[j])++count[Hi[j]];
        for(int i=t,s=0;i<n;++i)if((s+=count[i])>=i-t+1){deadline=i;break;}
        int j=-1;
        for(int x:order)if(!used[x]&&Lo[x]<=t&&Hi[x]<=deadline&&(preds[x]&~used).none()){
            j=x;break;
        }
        if(j<0)throw runtime_error("structural EDF");
        used.set(j);p.push_back(j);
    }
    if(eval(p).bill==INF)throw logic_error("invalid EDF parent");
    return p;
}
// Bill alone depends on the ideal, independent of the last vertex.
// This pass is also valid if the initial structural parent is over budget.
Seq minimum(const weighted::Model& m){
    int count=m.nodes.size();
    vector<I64> f(count,INF);Seq take(count,-1);
    for(int a=count-1;a>=0;--a){
        const auto& v=m.nodes[a];
        if(int(v.used.count())==n)f[a]=0;
        for(int j=v.from;j<v.to;++j){
            auto e=m.edges[j];
            I64 val=e.cost+f[e.to];
            if(val<f[a])f[a]=val,take[a]=j;
        }
    }
    Seq p;
    for(int i=0;take[i]>=0;){
        auto& e=m.edges[take[i]];
        p.push_back(e.job);i=e.to;
    }
    if(f[0]==INF||eval(p).bill!=fixedBill+f[0])throw logic_error("minimum-bill mismatch");
    return p;
}
Seq optimize(double deadline,uint64_t key){
    Seq p=seed();I64 first=eval(p).bill;
    cerr<<"edf "<<first<<' '<<capB<<'\n';
    for(int phase=0;phase<3&&sec()+.2<deadline-.18;phase++){
        auto m=make_unique<weighted::Model>();
        m->base=p;m->end=deadline-.18;m->accept(p);
        try{
            m->prices();
            if(phase==1)m->normalize();
            m->prepare(500000);m->graph();
            Seq q=minimum(*m);
            I64 value=eval(q).bill;
            cerr<<"phase "<<phase<<" cheapest "<<value<<" states "<<m->edges.size()<<" seconds "<<sec()<<'\n';
            if(value>capB){p=q;continue;}
            m->accept(q);
            m->H=max(1,Q+eval(m->answer).arcs.gain);
            m->bundle(true);
            if(m->unconstrainedCost>=0){
                measured=true;
                pressure|=m->unconstrainedCost>capB;
                cerr<<"budget_test projection="<<(phase==1?"relative":"absolute")
                    <<" free="<<m->unconstrainedCost<<" cap="<<capB
                    <<" violation="<<(m->unconstrainedCost>capB)<<'\n';
            }
            cerr<<"rate "<<m->price<<" passes "<<m->passes<<" seconds "<<sec()<<'\n';
        }catch(weighted::Stop&){}
        if(!m->answer.empty())p=m->answer;
        // Phase 2 revisits the absolute scale with a new anchor.  Do not spend
        // another graph or chart on a pair of budget-inactive projections.
        if(phase==1&&!pressure&&eval(p).bill<=capB)break;
    }
    if(eval(p).bill>capB)return {};
    if(!pressure){
        fallback=true;
        cerr<<"dag_fallback measured="<<measured<<" time="<<sec()<<'\n';
        return p;
    }
    auto chart=make_unique<restore::Chart>(key);
    chart->run(p,deadline,5);
    cerr<<"chart "<<chart->changes<<" seconds "<<sec()<<'\n';
    return chart->p;
}
}

namespace weight_trial {
using namespace routing;
Seq solve(double deadline,uint64_t seed,bool& active) {
    Seq s=topo;
    stable_sort(s.begin(),s.end(),[](int i,int j){return flip(job[i],job[j])>0;});
    if(eval(s).bill>capB){active=true;return dag::optimize(deadline,seed);}
    {
        auto model=make_unique<weighted::Model>();
        model->solve(s,min(deadline-.35,sec()+1.65),720000,false);
        cerr<<"weighted entry "<<model->estimate<<" "<<model->price<<" "<<model->passes<<" "<<sec()<<"\n";
        active=model->price>1.00001;
        if(!active)return {};
        s=model->answer;
    }
    if(sec()+.4<deadline-.42){
        auto model=make_unique<weighted::Model>();
        model->solve(s,deadline-.42,730000,true);
        cerr<<"weighted local "<<model->estimate<<" "<<model->price<<" "<<model->passes<<" "<<sec()<<"\n";
        s=model->answer;
    }
    if(sec()+.03<deadline){
        auto chart=make_unique<restore::Chart>(seed);
        chart->run(s,deadline,5);
        s=chart->p;
        cerr<<"weighted packed "<<chart->changes<<" "<<chart->totalMoves<<" "<<chart->packedActions<<" "<<sec()<<"\n";
    }
    return s;
}
}
