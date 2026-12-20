#pragma once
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
    void bundle(){
        wRisk=H/500000.;
        auto s=eval(answer);
        double unit=H*invB;
        I64 a=s.bill,b=pricePath(1);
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
