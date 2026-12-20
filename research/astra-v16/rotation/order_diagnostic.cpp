// Equal-work comparison of two price geometries. Development only.
#include "../tight/common.hpp"
#include "weighted.hpp"
namespace dag {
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
}
#include "order_profile.hpp"
using namespace routing;
double points(const Seq& route){
    auto v=eval(route);
    if(v.bill>capB)return 0.;
    return 100.*(Q+v.arcs.gain)/(Q+100000.*(n-1))*exp(-v.arcs.risk/500000.-v.bill*invB);
}
int main(){
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    auto q=make_unique<profile::Order>();
    q->init(q->cover());double t=sec();q->compute();double spent=sec()-t;
    auto seed=dag::seed();
    cout<<setprecision(13)<<n<<','<<q->chain.size()<<','<<q->minBill<<','<<capB<<','<<spent;
    for(int mode=0;mode<=1;++mode){
        auto m=make_unique<weighted::Model>();
        m->base=seed;m->end=120;m->accept(seed);m->prices();
        long long fixed=0,free=0,strict=0;
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            int x=seed[i],y=seed[j];
            if(preds[y][x])continue;
            I64 chain=q->cost[y][x];
            I64 alone=m->smithLower+(flip(job[x],job[y])>0?m->forced[x][y]:0);
            if(alone>chain)throw logic_error("chain charge below unconstrained");
            if(chain>capB)++fixed;
            if(alone>capB)++free;
            if(chain>alone)++strict;
            if(mode)m->forced[x][y]=m->forced[y][x]=chain-q->minBill;
        }
        if(!mode)cout<<','<<free<<','<<fixed<<','<<strict;
        m->prepare(500000);m->graph();
        Seq p=dag::minimum(*m);m->accept(p);
        if(!m->answer.empty()){
            m->H=max(1,Q+eval(m->answer).arcs.gain);
            m->bundle();
        }
        cout<<','<<m->edges.size()<<','<<m->price<<','<<eval(p).bill<<','<<points(m->answer);
    }
    cout<<','<<sec()<<'\n';
}
