// Development prototype for non-Smith structural anchors. Independent of
// the frozen V16a trial. Input = instance only, stdout = best legal route.
#include "../tight/common.hpp"
#include "weighted.hpp"
#include "chart.hpp"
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
            m->bundle();
            cerr<<"rate "<<m->price<<" passes "<<m->passes<<" seconds "<<sec()<<'\n';
        }catch(weighted::Stop&){}
        if(!m->answer.empty())p=m->answer;
    }
    if(eval(p).bill>capB)return {};
    auto chart=make_unique<restore::Chart>(key);
    chart->run(p,deadline,5);
    cerr<<"chart "<<chart->changes<<" seconds "<<sec()<<'\n';
    return chart->p;
}
}
int main(int argc,char**argv){
    using namespace routing;
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    auto p=dag::optimize(argc>1?min(3.96,stod(argv[1])):3.96,argc>2?stoull(argv[2]):15076213);
    if(eval(p).bill>capB)return 1;
    for(int u:p)cout<<u+1<<' ';
    cout<<'\n';
}
