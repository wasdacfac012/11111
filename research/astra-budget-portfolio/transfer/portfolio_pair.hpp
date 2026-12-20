#pragma once
#include "astra_band.hpp"
#include "exact_score_compare.hpp"
#include <numeric>
#include <algorithm>
#include <vector>
#include <utility>
#include <cstdint>
#include <functional>

namespace astra_portfolio {
using Z=__int128_t;
using LL=long long;
using Opt=astra_band::Option;
struct Delta {
    LL g=0,r=0,c=0;
    Delta plus(const Opt& o)const{return {g+o.dg,r+o.dr,c+o.dc};}
};
inline Delta delta(const Opt& o){return {o.dg,o.dr,o.dc};}
inline Z j(Delta d,LL B){return Z(500000)*d.c+Z(B)*d.r;}
template<class Stop>
int compare(LL x,Delta a,Delta b,LL B,Stop stop) {
    return astra_exact_compare::compare(x+a.g,j(a,B),x+b.g,j(b,B),Z(B)*500000,stop);
}
template<class Stop>
struct Envelope {
    const std::vector<Opt>& right;
    const std::vector<LL>& x;
    LL B;
    Stop expired;
    std::vector<int> node;
    bool resolved=true;
    std::size_t comparisons=0;
    Envelope(const std::vector<Opt>& a,const std::vector<LL>& b,LL cap,Stop stop)
        :right(a),x(b),B(cap),expired(stop),node(4*b.size()+4,-1){}
    bool gt(int a,int b,int at){
        if(a<0)return false;
        if(b<0)return true;
        ++comparisons;
        int v=compare(x[at],delta(right[a]),delta(right[b]),B,expired);
        if(v==2){resolved=false;return false;}
        return v>0||(v==0&&a<b);
    }
    void insert(int id,int k,int lo,int hi){
        if(!resolved)return;
        if(node[k]<0){node[k]=id;return;}
        int m=(lo+hi)/2;
        bool l=gt(id,node[k],lo),q=gt(id,node[k],m);
        if(q)std::swap(node[k],id);
        if(lo==hi)return;
        if(l!=q)insert(id,2*k,lo,m);
        else insert(id,2*k+1,m+1,hi);
    }
    int get(int i,int k,int lo,int hi){
        if(lo==hi)return node[k];
        int m=(lo+hi)/2;
        int z=i<=m?get(i,2*k,lo,m):get(i,2*k+1,m+1,hi);
        return gt(z,node[k],i)?z:node[k];
    }
};
struct Join {
    int l=-1,r=-1;
    Delta d;
    bool complete=true;
    std::size_t comparisons=0;
};
template<class Stop>
Join join(const std::vector<Opt>& L,const std::vector<Opt>& R,LL X,LL slack,LL B,bool reject_over,Stop expired,
          bool force_envelope=false){
    Join out;
    if(L.empty()||R.empty())return out;
    auto ok=[&](const Opt&o){return !reject_over||o.dc<=slack;};
    auto pick=[&](int a,int b){
        auto d=delta(L[a]).plus(R[b]);if(d.c>slack)return;
        if(out.l>=0){
            ++out.comparisons;
            auto v=compare(X,d,out.d,B,expired);
            if(v==2){out.complete=false;return;}
            if(v<=0)return;
        }
        out.l=a;out.r=b;out.d=d;
    };
    if(!force_envelope&&L.size()*R.size()<=3500){
        for(int a=0;a<(int)L.size()&&out.complete;++a){
            if((a&15)==0&&expired()){out.complete=false;break;}
            if(ok(L[a]))for(int b=0;b<(int)R.size()&&out.complete;++b)if(ok(R[b]))pick(a,b);
        }
        return out;
    }
    std::vector<int> q,rr;
    std::vector<LL> x;
    for(int i=0;i<(int)L.size();++i)if(ok(L[i])){q.push_back(i);x.push_back(X+L[i].dg);}
    for(int i=0;i<(int)R.size();++i)if(ok(R[i]))rr.push_back(i);
    if(q.empty()||rr.empty())return out;
    std::sort(x.begin(),x.end());x.erase(std::unique(x.begin(),x.end()),x.end());
    std::stable_sort(q.begin(),q.end(),[&](int a,int b){return L[a].dc>L[b].dc;});
    std::stable_sort(rr.begin(),rr.end(),[&](int a,int b){return R[a].dc<R[b].dc;});
    Envelope<Stop> e(R,x,B,expired);
    int z=0;
    for(int a:q){
        if(expired()||!e.resolved||!out.complete){out.complete=false;break;}
        while(z<(int)rr.size()&&R[rr[z]].dc<=slack-L[a].dc&&e.resolved)e.insert(rr[z++],1,0,(int)x.size()-1);
        if(!e.resolved){out.complete=false;break;}
        int at=std::lower_bound(x.begin(),x.end(),X+L[a].dg)-x.begin();
        int b=e.get(at,1,0,(int)x.size()-1);
        if(!e.resolved){out.complete=false;break;}
        if(b>=0)pick(a,b);
    }
    out.comparisons+=e.comparisons;
    return out;
}
}
