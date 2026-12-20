#include "../tight/common.hpp"
#include "profile.hpp"
#include "free_word.hpp"
int main(){
    using namespace routing;
    AstraTextReader reader;if(!reader.load()||!reader.finish())return 2;
    auto m=make_unique<profile::Engine>();
    m->init(m->cover());double t=sec();m->matrix();double elapsed=sec()-t;
    independent::Table independentCost;double probe=sec();independentCost.build();
    I64 raw[Max][Max];
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)raw[i][j]=independentCost.pairCost(i,j);
    probe=sec()-probe;
    int seen=0,structural=0,over=0,strict=0,words=0,chainsOnly=0,tighter=0;
    I64 floor=fixedBill;
    for(int i=0;i<n;++i)for(int j=0;j<i;++j)
        floor+=min(job[i].tok*job[j].fee,job[j].tok*job[i].fee);
    for(int u=0;u<=n;++u)for(int v=0;v<=n;++v)if(u!=v){
        if(u==n&&Lo[v])continue;
        if(v==n&&Hi[u]!=n-1)continue;
        if(u!=n&&v!=n&&(preds[u][v]||(succs[u]&preds[v]).any()||max(Lo[u]+1,Lo[v])>min(Hi[u]+1,Hi[v])))continue;
        ++seen;I64 c=m->cost[u][v];
        if(c==INF)++structural;else if(c>capB)++over;
        if(u<n&&v<n&&c<INF){
            I64 direct=floor+max(0LL,-flip(job[u],job[v]));
            if(direct<=capB&&c>capB)++strict;
            I64 free=direct;
            for(int i=0;i<n;i++)if(i!=u&&i!=v){
                I64 a=flip(job[u],job[i]),b=flip(job[v],job[i]);
                free+=min(max(0LL,a)+max(0LL,b),max(0LL,-a)+max(0LL,-b));
            }
            if(free!=raw[u][v])throw logic_error("free formula");
            if(free>c)throw logic_error("independent charge exceeds chain minimum");
            if(free<c)++tighter;
            if(free>capB)++words;
            if(free<=capB&&c>capB)++chainsOnly;
        }
    }
    cout<<n<<','<<m->chain.size()<<','<<seen<<','<<structural<<','<<over<<','<<strict<<','<<words<<','<<chainsOnly<<','<<tighter<<','<<elapsed<<','<<probe<<','<<sec()<<"\n";
}
