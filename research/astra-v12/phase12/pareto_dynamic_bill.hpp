#ifndef ASTRA_PARETO_DYNAMIC_BILL_HPP
#define ASTRA_PARETO_DYNAMIC_BILL_HPP
#include "pareto_envelope.hpp"
#include <numeric>
#include <climits>

// Reversible O(n^2) additional work over one complete root-to-leaf path,
// assuming transitive ancestor matrix supplied by caller. Use on an active
// DFS/replay path; a copy of this class per global heap node is not advised.
namespace astra_pareto {
struct DynamicPrefixBill {
    int n,depth=0;
    L lower,upper,prefix_cost,output=0;
    bool valid=true;
    std::vector<L> out,price,delta,max_delta;
    std::vector<int> lo,hi,cond,pending,byhi,cursor;
    std::vector<unsigned char> live;
    std::vector<std::vector<unsigned char>> pred; // pred[i][j]: i precedes j
    std::vector<std::vector<signed char>> orient;
    std::vector<std::vector<L>> mn,mx;
    struct EdgeChange{int i,j; L oldmin,oldmax;};
    struct Undo{
        int j;
        bool valid;
        L lower,upper,prefix_cost,output;
        std::vector<L> delta,max_delta;
        std::vector<int> cond,pending,cursor;
        std::vector<EdgeChange> edges;
    };
    std::vector<Undo> history;
    DynamicPrefixBill(std::vector<L> out_,std::vector<L> price_,L fixed,
                      std::vector<int> lo_,std::vector<int> hi_,
                      std::vector<std::vector<unsigned char>> closure)
      :n(out_.size()),lower(fixed),upper(fixed),prefix_cost(fixed),
       out(std::move(out_)),price(std::move(price_)),delta(n),max_delta(n),
       lo(std::move(lo_)),hi(std::move(hi_)),cond(n),pending(n),byhi(n),cursor(n),
       live(n,1),pred(std::move(closure)),orient(n,std::vector<signed char>(n)),
       mn(n,std::vector<L>(n)),mx(n,std::vector<L>(n)) {
         std::iota(byhi.begin(),byhi.end(),0);
         std::sort(byhi.begin(),byhi.end(),[&](int i,int j){return hi[i]<hi[j];});
         for(int i=0;i<n;++i)for(int j=0;j<n;++j)pending[j]+=pred[i][j];
         for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
            L a=out[i]*price[j],b=out[j]*price[i];
            if(pred[i][j] && pred[j][i])valid=false;
            if(pred[i][j])mn[i][j]=mx[i][j]=a,orient[i][j]=1,orient[j][i]=-1;
            else if(pred[j][i])mn[i][j]=mx[i][j]=b,orient[i][j]=-1,orient[j][i]=1;
            else mn[i][j]=std::min(a,b),mx[i][j]=std::max(a,b);
            mn[j][i]=mn[i][j];mx[j][i]=mx[i][j];
            lower+=mn[i][j];upper+=mx[i][j];
         }
         for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j){
            delta[i]+=out[i]*price[j]-mn[i][j];
            max_delta[i]+=out[i]*price[j]-mx[i][j];
         }
         update_ranks(nullptr);
    }
    void enforce(int i,int j,std::vector<EdgeChange>* log){
        if(i==j || !live[i]||!live[j])return;
        if(orient[i][j]==1)return;
        if(orient[i][j]==-1){valid=false;return;}
        if(log)log->push_back({i,j,mn[i][j],mx[i][j]});
        L cost=out[i]*price[j];
        L a=cost-mn[i][j],b=cost-mx[i][j];
        orient[i][j]=1;orient[j][i]=-1;
        mn[i][j]=mn[j][i]=mx[i][j]=mx[j][i]=cost;
        lower+=a;upper+=b;
        delta[i]-=a;delta[j]-=a;max_delta[i]-=b;max_delta[j]-=b;
    }
    void update_ranks(std::vector<EdgeChange>* log){
        for(int j=0;j<n;++j)if(live[j]){
            cond[j]=std::max(lo[j],depth+pending[j]);
            if(cond[j]>hi[j])valid=false;
            while(cursor[j]<n&&hi[byhi[cursor[j]]]<=cond[j]){
                int i=byhi[cursor[j]++];
                enforce(i,j,log);
            }
        }
    }
    bool legal_next(int j)const{
        return valid&&j>=0&&j<n&&live[j]&&pending[j]==0&&
               cond[j]<=depth&&depth<=hi[j];
    }
    L lower_if(int j)const{return lower+delta[j];}
    L upper_if(int j)const{return upper+max_delta[j];}
    bool take(int j){
        if(!legal_next(j))throw std::invalid_argument("take called on impossible prefix");
        Undo u{j,valid,lower,upper,prefix_cost,output,delta,max_delta,cond,pending,cursor,{}};
        lower+=delta[j];upper+=max_delta[j];live[j]=0;
        prefix_cost+=output*price[j];output+=out[j];++depth;
        for(int k=0;k<n;++k)if(live[k]){
           delta[k]-=out[k]*price[j]-mn[k][j];
           max_delta[k]-=out[k]*price[j]-mx[k][j];
           pending[k]-=pred[j][k];
        }
        update_ranks(&u.edges);history.push_back(std::move(u));
        return valid;
    }
    void undo(){
        if(history.empty())throw std::invalid_argument("empty history");
        Undo u=std::move(history.back());history.pop_back();
        for(auto it=u.edges.rbegin();it!=u.edges.rend();++it){
            int i=it->i,j=it->j;
            orient[i][j]=orient[j][i]=0;
            mn[i][j]=mn[j][i]=it->oldmin;
            mx[i][j]=mx[j][i]=it->oldmax;
        }
        live[u.j]=1;--depth;valid=u.valid;
        lower=u.lower;upper=u.upper;prefix_cost=u.prefix_cost;output=u.output;
        delta=std::move(u.delta);max_delta=std::move(u.max_delta);
        cond=std::move(u.cond);pending=std::move(u.pending);cursor=std::move(u.cursor);
    }
};
}
#endif
