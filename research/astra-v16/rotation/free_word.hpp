#pragma once
// Exact forced-word lower bound from Smith prefix sums.
// Build after reading the instance, then query a task subsequence to be
// forced into consecutive positions. Precedence and windows are dropped.
namespace independent {
using namespace routing;
struct Table {
    Load prefix[Max];
    int pos[Max];
    I64 incidence[Max],floor;
    Seq order;
    void build(){
        order.resize(n);iota(order.begin(),order.end(),0);
        stable_sort(order.begin(),order.end(),[](int i,int j){return flip(job[i],job[j])>0;});
        prefix[0]={};floor=fixedBill;
        for(int k=0;k<n;++k){
            int i=order[k];pos[i]=k;
            floor+=prefix[k].tok*job[i].fee;
            prefix[k+1]=prefix[k]+job[i];
        }
        for(int k=0;k<n;++k){
            int x=order[k];
            incidence[x]=prefix[k].tok*job[x].fee+job[x].tok*(prefix[n].fee-prefix[k+1].fee);
        }
    }
    int split(Load block)const{
        int l=0,r=n;
        while(l<r){
            int mid=(l+r)/2;
            if(flip(job[order[mid]],block)>=0)l=mid+1;
            else r=mid;
        }
        return l;
    }
    I64 pairCost(int u,int v)const{
        if(u==v)return INF;
        if(u==n)return floor-incidence[v]+job[v].tok*(prefix[n].fee-job[v].fee);
        if(v==n)return floor-incidence[u]+(prefix[n].tok-job[u].tok)*job[u].fee;
        Load z=job[u]+job[v];
        int cut=split(z);
        I64 old=floor-incidence[u]-incidence[v]+min(job[u].tok*job[v].fee,job[v].tok*job[u].fee);
        I64 left=prefix[cut].tok,right=prefix[n].fee-prefix[cut].fee;
        if(pos[u]<cut)left-=job[u].tok;else right-=job[u].fee;
        if(pos[v]<cut)left-=job[v].tok;else right-=job[v].fee;
        return old+job[u].tok*job[v].fee+left*z.fee+z.tok*right;
    }
    I64 word(Seq p)const{
        if(p.empty())return INF;
        I64 old=floor;
        Load z{};
        bitset<Max> seen;
        for(int i:p){
            if(i<0||i>=n||seen[i])return INF;
            seen.set(i);
            old+=z.tok*job[i].fee-incidence[i];
            z=z+job[i];
        }
        int cut=split(z);
        sort(p.begin(),p.end(),[&](int i,int j){return pos[i]<pos[j];});
        I64 left=prefix[cut].tok,right=prefix[n].fee-prefix[cut].fee,tok=0;
        for(int i:p){
            old+=tok*job[i].fee;tok+=job[i].tok;
            if(pos[i]<cut)left-=job[i].tok;else right-=job[i].fee;
        }
        return old+left*z.fee+z.tok*right;
    }
};
}
