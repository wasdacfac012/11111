// Compare the integer first pass with all feasible permutations in the same graph.
#include "../tight/common.hpp"
#include "../rotation/weighted.hpp"
using namespace routing;
using namespace weighted;
struct Check:Model{
#include "first.inc"
};
int main(){
    using J=__int128_t;
    mt19937 random(397503833);
    long long seen=0,inside=0,pressure=0,tied=0,rounds=320;
    for(int t=0;t<rounds+2;t++){
        bool tie=t>=rounds;
        n=tie?2:5+t%4;Q=5000;
        fixedBill=tie?99999:1000+random()%10000;
        topo.clear();
        for(int i=0;i<n;i++){
            topo.push_back(i);pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();
            Lo[i]=tie||t%3?0:random()%(i+1);
            Hi[i]=tie||t%3?n-1:i+random()%(n-i);
            job[i]={1+int(random()%120),1+int(random()%240)};
            if(tie)job[i]={1+2*((i+t)&1),1};
            for(int j=0;j<i;++j)if(!tie&&random()%4==0){
                pre[i].push_back(j);post[j].push_back(i);
                preds[i]|=preds[j];preds[i].set(j);
                Lo[i]=max(Lo[i],Lo[j]+1);
            }
            for(int j=0;j<n;j++){
                arc[i][j]={int(random()%100001),int(random()%1001)};
                if(tie)arc[i][j]={i!=j&&((i+t)&1)?2:0,0};
            }
        }
        for(int i=n-1;i>=0;i--){
            arc[n][i]={};
            for(int j:post[i]){
                succs[i]|=succs[j];succs[i].set(j);
                Hi[i]=min(Hi[i],Hi[j]-1);
            }
        }
        capB=tie?100000:(t%4?eval(topo).bill:1000000000000000LL);
        invB=1./capB;
        auto g=make_unique<Check>();g->base=topo;g->end=sec()+10;g->prices();
        if(t%2&&!tie)g->normalize();
        g->prepare(tie?1000:40+random()%200);g->graph();
        I64 H=tie?100000:1+random()%100000000;
#ifdef NEAR_CAP
        if(!tie){
            vector<I64> cheapest(g->nodes.size(),INF);
            for(int i=int(g->nodes.size())-1;i>=0;i--){
                auto& q=g->nodes[i];
                if(int(q.used.count())==n)cheapest[i]=0;
                for(int j=q.from;j<q.to;j++){
                    auto& e=g->edges[j];
                    cheapest[i]=min(cheapest[i],e.cost+cheapest[e.to]);
                }
            }
            capB=fixedBill+cheapest[0];
            invB=1./capB;
            H=5000;
        }
#endif
        g->H=H;
        I64 low=INF,high=0;
        J best=-(J(1)<<120);
        Seq p=topo;
        do{
            seen++;
            auto s=eval(p);if(s.bill==INF)continue;
            bitset<Max> used;
            for(int x:p){
                if((g->earlier[x]&~used).any())break;
                used.set(x);
            }
            if(int(used.count())!=n)continue;
            inside++;
            J z=J(capB)*(500000LL*s.arcs.gain-H*s.arcs.risk)-J(500000)*H*s.bill;
            if(z>best)best=z,low=high=s.bill;
            else if(z==best)low=min(s.bill,low),high=max(s.bill,high);
        }while(next_permutation(p.begin(),p.end()));
        if(high>low)tied++;
        if(tie&&!(high>capB&&low==capB))throw logic_error("bad tie fixture");
        I64 first=g->exactFirst();
        if(low!=first)throw logic_error("first minimum tie");
        if(first>capB)pressure++;
        else if(eval(g->answer).bill!=first)throw logic_error("first recovery");
    }
    cout<<"instances,permutations,inside,pressure,different_cost_ties,errors\n"
        <<rounds+2<<','<<seen<<','<<inside<<','<<pressure<<','<<tied<<",0\n";
}
