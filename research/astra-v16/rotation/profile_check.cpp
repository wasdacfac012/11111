// Compare every directed adjacency and random longer prescribed words
// with exhaustive chain-respecting permutations. No windows imposed.
#include "../tight/common.hpp"
#include "order_profile.hpp"
#include "order_fast.hpp"
#include "free_word.hpp"
using namespace routing;
int main(int argc,char**argv){
    mt19937 rng(104057);
    long long tests=argc>1?stoi(argv[1]):300;
    long long checked=0,legal=0,arcs=0,words=0,impossible=0;
    auto speed=make_unique<profile::FastOrder>();auto scan=make_unique<profile::FastOrder>();
    auto cond=make_unique<profile::Order>();auto m=make_unique<profile::Engine>();independent::Table freePrice;
    long long extra=0,blocks=0,ordered=0;
    for(int t=0;t<tests;++t){
        n=5+t%4;fixedBill=100+rng()%50000;
        Seq orig(n);iota(orig.begin(),orig.end(),0);
        shuffle(orig.begin(),orig.end(),rng);
        int k=1+rng()%n;
        vector<Seq> c(k);vector<int> parent(n,-1);
        for(int z=0;z<n;++z){
            int x=orig[z],i=z<k?z:rng()%k;
            if(!c[i].empty())parent[x]=c[i].back();
            c[i].push_back(x);
            job[x]={int(rng()%101),int(1+rng()%73)};
            if(t%7==0)job[x].tok=job[x].fee*3;
            if(t%13==0&&z%2)job[x].tok=0;
        }
        speed->compute(c);scan->compute(c,true);cond->init(c);cond->compute();m->init(c);m->matrix();freePrice.build();
        vector<Seq> wanted;
        for(int i=0;i<15;++i){
            Seq p=orig;
            if(i%2)shuffle(p.begin(),p.end(),rng);
            int len=2+rng()%(n-1),a=rng()%(n+1-len);
            wanted.emplace_back(p.begin()+a,p.begin()+a+len);
        }
        vector<I64> opt(wanted.size(),INF);
        vector<vector<I64>> best(n+1,vector<I64>(n+1,INF));
        vector<vector<I64>> bestOrder(n,vector<I64>(n,INF));
        Seq p(n);iota(p.begin(),p.end(),0);
        do{
            ++checked;bool ok=true;int seen=0;
            I64 bill=fixedBill,tok=0;
            for(int x:p){
                if(parent[x]>=0&&!(seen&(1<<parent[x])))ok=false;
                seen|=1<<x;bill+=tok*job[x].fee;tok+=job[x].tok;
            }
            if(!ok)continue;
            ++legal;
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)bestOrder[p[i]][p[j]]=min(bestOrder[p[i]][p[j]],bill);
            int last=n;
            for(int x:p)best[last][x]=min(best[last][x],bill),last=x;
            best[last][n]=min(best[last][n],bill);
            for(int j=0;j<int(wanted.size());++j){
                auto& v=wanted[j];
                if(search(p.begin(),p.end(),v.begin(),v.end())!=p.end())opt[j]=min(opt[j],bill);
            }
        }while(next_permutation(p.begin(),p.end()));
        for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)if(i!=j){
            ++arcs;
            if(i<n&&j<n){
                ++ordered;
                if(bestOrder[i][j]!=scan->cost[i][j])throw logic_error("scan mismatch");
                if(bestOrder[i][j]!=speed->cost[i][j])throw logic_error("accelerated order mismatch");
                if(bestOrder[i][j]!=cond->cost[i][j])throw logic_error("order mismatch");
                if(min(bestOrder[i][j],bestOrder[j][i])!=cond->minBill)throw logic_error("min bill");
            }
            auto zz=freePrice.pairCost(i,j);
            if(zz>best[i][j]||(k==n&&zz!=best[i][j]))throw logic_error("free pair");
            if(k==n)++extra;
            if(best[i][j]==INF)++impossible;
            if(m->cost[i][j]!=best[i][j])throw logic_error("forced arc mismatch");
            if(i<n&&j<n&&m->word({i,j})!=best[i][j])throw logic_error("word mismatch");
        }
        for(int i=0;i<int(wanted.size());++i){
            ++words;
            auto zz=freePrice.word(wanted[i]);
            if(zz>opt[i]||(k==n&&zz!=opt[i]))throw logic_error("free word");
            if(k==n)++blocks;
            if(opt[i]!=m->word(wanted[i]))throw logic_error("multi-word mismatch");
        }
    }
    cout<<"cases,orders,legal,adjacencies,infeasible_adjacencies,words,free_exact_arcs,free_exact_words,ordered_pairs,violations\n"
        <<tests<<','<<checked<<','<<legal<<','<<arcs<<','<<impossible<<','<<words<<','<<extra<<','<<blocks<<','<<ordered<<",0\n";
}
