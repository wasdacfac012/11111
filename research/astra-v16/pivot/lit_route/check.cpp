#include "repair.hpp"
using namespace repair;
int main(){
    mt19937 gen(257311);
    int cases=160;
    I all=0,subs=0,ok=0,feasible=0,violated=0,duplicates=0,unknown=0;
    for(int it=0;it<cases;it++){
        int n=5+it%4,L=n+int(gen()%4);V lo(n),hi(n),o(n),p(n),walk;
        vector<vector<bool>> less(n,vector<bool>(n));
        for(int i=0;i<n;i++){
            lo[i]=it%2?gen()%(i+1):0;hi[i]=it%2?i+gen()%(n-i):n-1;
            o[i]=gen()%1000;p[i]=1+gen()%1000;
            for(int j=0;j<i;j++)if(gen()%5==0){
                less[j][i]=true;
                for(int k=0;k<j;k++)if(less[k][j])less[k][i]=true;
            }
        }
        auto pred=[&](int x,int y)->bool{return less[x][y];};
        vector<I> cost;
        for(int i=0;i<L;i++){
            walk.push_back(gen()%n);cost.push_back(it%3?I(gen()%27)-4:1);
        }
        if(int(set<int>(walk.begin(),walk.end()).size())<L)duplicates++;
        V kept=repair::select(walk,cost,pred),chain;
        I obtained=0,maximum=0;
        for(int j:kept)chain.push_back(walk[j]),obtained+=cost[j];
        for(int s=0;s<(1<<L);s++){
            subs++;
            I v=0;bool yes=true;
            for(int i=0;i<L;i++)if((s>>i)&1){
                v+=cost[i];
                for(int j=0;j<i;j++)if((s>>j)&1)if(walk[i]==walk[j]||pred(walk[i],walk[j]))yes=false;
            }
            if(yes)maximum=max(v,maximum);
        }
        if(obtained!=maximum)throw logic_error("weight");
        V perm(n);iota(perm.begin(),perm.end(),0);
        auto eval=[&](const V& r,bool windows){
            int head=0;I tokens=0,c=175;
            if(int(r.size())!=n)return inf;
            for(int i=0;i<n;i++){
                int x=r[i];
                if(windows&&(lo[x]>i||hi[x]<i))return inf;
                for(int j=0;j<i;j++)if(r[j]==x||pred(x,r[j]))return inf;
                if(head<int(chain.size())&&chain[head]==x)head++;
                c+=tokens*p[x];tokens+=o[x];
            }
            return head==int(chain.size())?c:inf;
        };
        I budget=175,generated=0;
        for(int u:perm)budget+=generated*p[u],generated+=o[u];
        I best=inf,best0=inf;
        do{
            all++;best=min(best,eval(perm,true));best0=min(best0,eval(perm,false));
        }while(next_permutation(perm.begin(),perm.end()));
        if(best0==inf)throw logic_error("non-extendible");
        Result sol=repair::insert(n,chain,lo,hi,o,p,175,pred);
        if(!sol.complete||sol.cost!=best||(sol.cost!=inf&&eval(sol.path,true)!=best))throw logic_error("bill");
        ok+=best!=inf;
        feasible+=best<=budget;
        violated+=best<inf&&best>budget;
        auto tiny=repair::insert(n,chain,lo,hi,o,p,175,pred,1);
        unknown+=!tiny.complete;
    }
    cout<<"cases,walks_with_duplicates,subsequences,permutations,window_compatible,budget_ok,budget_fail,capacity_unknown,errors\n"
        <<cases<<','<<duplicates<<','<<subs<<','<<all<<','<<ok<<','<<feasible<<','<<violated<<','<<unknown<<",0\n";
}
