// Extracted seed and minimum routines verified against permutation enumeration.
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
using namespace routing;
int main(int argc,char**argv){
    int rounds=argc>1?stoi(argv[1]):240;
    mt19937 rng(58712740);
    long long orders=0,structural=0,restricted=0,over=0,repair=0,smithFail=0;
    for(int caseId=0;caseId<rounds;++caseId){
        n=5+caseId%4;topo.clear();fixedBill=1000+rng()%20000;
        for(int i=0;i<n;i++){
            pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();
            topo.push_back(i);job[i]={int(rng()%101),1+int(rng()%75)};
            Lo[i]=caseId%3?rng()%(i+1):0;
            Hi[i]=caseId%3?i+rng()%(n-i):n-1;
            for(int j=0;j<i;++j)if(rng()%6==0){
                pre[i].push_back(j);post[j].push_back(i);
                preds[i]|=preds[j];preds[i].set(j);
                Lo[i]=max(Lo[i],Lo[j]+1);
            }
        }
        for(int i=n-1;i>=0;--i)for(int j:post[i]){
            succs[i]|=succs[j];succs[i].set(j);
            Hi[i]=min(Hi[i],Hi[j]-1);
        }
        Seq p=dag::seed();
        auto m=make_unique<weighted::Model>();
        m->base=p;m->end=sec()+30;m->prices();m->prepare(15+rng()%70);m->graph();
        Seq small=dag::minimum(*m);
        auto q=topo;I64 b=INF,b2=INF;
        do{
            ++orders;
            auto t=eval(q);if(t.bill==INF)continue;
            ++structural;b=min(b,t.bill);
            bitset<Max> visited;bool ok=true;
            for(int x:q){
                if((m->earlier[x]&~visited).any())ok=false;
                visited.set(x);
            }
            if(ok){++restricted;b2=min(b2,t.bill);}
        }while(next_permutation(q.begin(),q.end()));
        if(b2!=eval(small).bill)throw logic_error("restricted charge");
        m->prepare(500000);m->graph();
        Seq full=dag::minimum(*m);
        if(eval(full).bill!=b)throw logic_error("full charge");
        capB=b;
        if(eval(p).bill>capB){++over;repair+=b2==b;}
        stable_sort(q.begin(),q.end(),[](int i,int j){return flip(job[i],job[j])>0;});
        if(eval(q).bill>capB)++smithFail;
    }
    cout<<"cases,orders,structural,restricted,smith_invalid,edf_over_when_cap_equals_min,repaired_by_restricted,errors\n"
        <<rounds<<','<<orders<<','<<structural<<','<<restricted<<','<<smithFail<<','<<over<<','<<repair<<",0\n";
}
