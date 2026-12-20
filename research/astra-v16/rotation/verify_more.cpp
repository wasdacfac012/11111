// Independent permutation checks for the reversal-cost theorem, ideal graph,
// and untruncated separable permutation chart.
#include "../tight/common.hpp"
#include "weighted.hpp"
#include "chart.hpp"
using namespace routing;
bool separable(const Seq& p,int a,int b){
    if(b-a==1)return true;
    for(int k=a+1;k<b;++k){
        auto x=minmax_element(p.begin()+a,p.begin()+k);
        auto y=minmax_element(p.begin()+k,p.begin()+b);
        if(!(*x.second<*y.first||*x.first>*y.second))continue;
        if(separable(p,a,k)&&separable(p,k,b))return true;
    }
    return false;
}
int main(int argc,char**argv){
    mt19937 rnd(7601725);
    int rounds=argc>1?stoi(argv[1]):120;
    long long used=0,legal=0,restricted=0,pairs=0,charts=0,capped=0;
    for(int trial=0;trial<rounds;++trial){
        n=5+trial%3;fixedBill=0;Q=1;
        topo.clear();
        for(int i=0;i<=n;++i){
            pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();
            for(int j=0;j<=n;j++)arc[i][j]=i==n||j==n?Link{}:Link{int(rnd()%99990),int(rnd()%1001)};
        }
        for(int i=0;i<n;i++){
            topo.push_back(i);
            job[i]={int(rnd()%70),1+int(rnd()%38)};
            Q+=rnd()%60001;fixedBill+=job[i].fee*51;
            Lo[i]=trial%3?rnd()%(i+1):0;
            Hi[i]=trial%3?i+rnd()%(n-i):n-1;
            for(int j=0;j<i;++j)if(rnd()%13==0){
                preds[i]|=preds[j];preds[i].set(j);
                pre[i].push_back(j);post[j].push_back(i);
            }
            for(int j=0;j<i;++j)if(preds[i][j]){
                Lo[i]=max(Lo[i],Lo[j]+1);succs[j].set(i);
            }
        }
        for(int j=n-1;j>=0;--j)for(int i=j+1;i<n;++i)
            if(preds[i][j])Hi[j]=min(Hi[j],Hi[i]-1);
        capB=eval(topo).bill+1+int(rnd()%120);invB=1./capB;
        auto m=make_unique<weighted::Model>();
        m->solve(topo,sec()+30,20+int(rnd()%80));
        m->wRisk=m->H/500000.;
        double mu=1+.1*(rnd()%500);
        m->pricePath(mu);
        Seq p=topo;
        double actual=-1e100,graph=-1e100;
        I64 delta[8][8];
        for(auto& r:delta)fill_n(r,8,INF);
        do{
            ++used;
            I64 pay=fixedBill,tok=0;
            for(int i:p)pay+=job[i].fee*tok,tok+=job[i].tok;
            for(int i=0;i<n;++i)for(int j=i+1;j<n;j++){
                int x=p[i],y=p[j];
                delta[x][y]=min(delta[x][y],pay-m->smithLower);
            }
            auto s=eval(p);if(s.bill==INF)continue;
            weighted::Mask seen;bool ok=true;
            for(int x:p){
                if((m->earlier[x]&~seen).any())ok=false;
                seen.set(x);
            }
            if(ok){
                ++restricted;
                graph=max(graph,s.arcs.gain-m->wRisk*s.arcs.risk-mu*m->H*invB*(s.bill-fixedBill));
            }
            if(s.bill>capB)continue;
            ++legal;
            if(separable(p,0,n))actual=max(actual,m->score(s));
        }while(next_permutation(p.begin(),p.end()));
        if(abs(m->value[0].score-graph)>1e-5)throw logic_error("restricted graph");
        for(int i=0;i<n;++i)for(int j=0;j<i;++j){
            if(max(delta[i][j],delta[j][i])!=m->forced[i][j])throw logic_error("pair reversal");
            ++pairs;
        }
        auto tree=make_unique<restore::Chart>(trial);
        tree->run(topo,sec()+10,4);
        if(abs(actual-m->score(eval(tree->p)))>1e-10)throw logic_error("separable chart");
        ++charts;
        auto pack=make_unique<restore::Chart>(trial);
        if(trial%3==0){
            pack->run(topo,sec()+.002,5);
            if(eval(pack->p).bill>capB||m->score(eval(pack->p))<m->score(eval(topo))-1e-10)
                throw logic_error("packing");
            ++capped;
        }
    }
    cout<<"cases,orders,legal,restricted_structural,forced_pairs,separable_charts,packing_tests,violations\n"
        <<rounds<<','<<used<<','<<legal<<','<<restricted<<','<<pairs<<','<<charts<<','<<capped<<",0\n";
}
