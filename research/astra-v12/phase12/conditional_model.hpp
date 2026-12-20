#pragma once
#include "rank_primal_model.hpp"
namespace astra_primal {
// Exact prefix-conditioned cumulative coordinate intervals. The residual
// two assignments share their original global task/rank IDs, but no longer
// profit from modes made impossible by the already-fixed prefix.
struct ConditionalRanges {
    vector<int> low,high,rl,rh;
    bitset<Max> active;
    int first=0,S=0;
    ConditionalRanges():low(n*n,1),high(n*n,0),rl(n,n),rh(n,-1){}
    int l(int i,int t)const{return low[i*n+t];}
    int h(int i,int t)const{return high[i*n+t];}
    bool build(const bitset<Max>&a,int t,int s,double end){
        active=a;first=t;S=s;
        vector<int> order;
        for(int i=0;i<n;++i)if(active[i]){
            order.push_back(i);
            rl[i]=max(Lo[i],t+int((graph.prec[i]&active).count()));
            rh[i]=min(Hi[i],n-1-int((graph.succ[i]&active).count()));
        }
        sort(order.begin(),order.end(),[](int i,int j){return c.O[i]<c.O[j];});
        int critical=criticalLeft(active,first);
        for(int i:order){
            if(sec()>end)return false;
            for(int r=rl[i];r<=rh[i];++r){
                if(r<t||r>=n)continue;
                if(r==first&&(Hi[i]>critical||(graph.prec[i]&active).any()))continue;
                int must=S,num=0,optional=0,freeO[Max];bool bad=false;
                for(int j:order)if(i!=j){
                    bool before=graph.prec[i][j]||rh[j]<=r;
                    bool after=graph.succ[i][j]||rl[j]>=r;
                    if(before&&after){bad=true;break;}
                    if(before){must+=c.O[j];++num;}
                    else if(!after)freeO[optional++]=c.O[j];
                }
                int extra=r-first-num;
                if(bad||extra<0||extra>optional)continue;
                int lo=must,hi=must;
                for(int q=0;q<extra;++q){lo+=freeO[q];hi+=freeO[optional-1-q];}
                lo=max(lo,graph.lo[i][r]);hi=min(hi,graph.hi[i][r]);
                if(lo<=hi){low[i*n+r]=lo;high[i*n+r]=hi;}
            }
        }
        return true;
    }
};

inline L conditionalSlot(const JointModel&m,int j,int t,int l,int h){
    if(l>h)return astra_inc::FORBIDDEN;
    L best=-inf,base=c.credit(j,t)+m.slope[j]*t+m.shift[j];
    int off=(n+1)*m.nb;
    for(int z=c.bin(l);z<=c.bin(h);++z){
        int k=j*m.nb+z;best=max(best,base-m.price[k]-m.price[off+k]);
    }
    return best;
}
inline L conditionalSlot(const RankJointModel&m,int j,int t,int l,int h){
    if(l>h)return astra_inc::FORBIDDEN;
    int z=j*m.nb+m.rb(t),off=(n+1)*m.nb;
    L base=c.credit(j,t)+m.slope[j]*t+m.shift[j]-m.price[z]-m.price[off+z];
    if(!m.massNb)return base;
    base+=m.massSlope[j]*t+m.massShift[j];
    L best=-inf;
    int d=(n+1)*m.massNb;
    for(int b=c.bin(l);b<=c.bin(h);++b){
        int k=j*m.massNb+b;best=max(best,base-m.massPrice[k]-m.massPrice[d+k]);
    }
    return best;
}

inline L arcMassRange(const JointModel&m,const Edge&e,int l,int h){
    if(l>h)return astra_inc::FORBIDDEN;
    int off=(n+1)*m.nb;L best=-inf;
    for(int s=l;s<=h;){
        int a=c.bin(s),b=c.bin(s+c.O[e.i]);
        int end=min(h,min((a+1)*c.step-1,(b+1)*c.step-1-c.O[e.i]));
        int x=clamp(e.m,s,end);
        best=max(best,e.g-c.charge(e.val(x))+m.price[e.i*m.nb+a]+m.price[off+e.j*m.nb+b]);
        s=end+1;
    }
    return best;
}
inline L conditionalArc(const JointModel&m,const ConditionalRanges&r,int i,int j){
    int key=graph.key[i][j];
    if(key<0)return astra_inc::FORBIDDEN;
    const Edge&e=graph.edge[key];
    if(j==n){
        if(r.l(i,n-1)>r.h(i,n-1))return astra_inc::FORBIDDEN;
        return m.arcActual(i,n,c.tot-c.O[i]);
    }
    int left=INT_MAX,right=-1;
    for(int t=max(r.rl[i],r.rl[j]-1);t<=min(r.rh[i],r.rh[j]-1);t++){
        if(t<r.first||t>=n-1||r.l(i,t)>r.h(i,t)||r.l(j,t+1)>r.h(j,t+1))continue;
        int l=max(r.l(i,t),r.l(j,t+1)-c.O[i]),h=min(r.h(i,t),r.h(j,t+1)-c.O[i]);
        if(l<=h){left=min(left,l);right=max(right,h);}
    }
    return arcMassRange(m,e,max(left,e.lo),min(right,e.hi));
}
inline L conditionalArc(const RankJointModel&m,const ConditionalRanges&r,int i,int j){
    int key=graph.key[i][j];if(key<0)return astra_inc::FORBIDDEN;
    const Edge&e=graph.edge[key];
    if(j==n){
        if(r.l(i,n-1)>r.h(i,n-1))return astra_inc::FORBIDDEN;
        return m.arcActual(i,n,c.tot-c.O[i],n-1);
    }
    L best=astra_inc::FORBIDDEN;
    int left=INT_MAX,right=-1,a=-1,b=-1,off=(n+1)*m.nb;
    auto flush=[&](){
        int l=max(left,e.lo),h=min(right,e.hi);
        if(l<=h){
            L v=-inf;
            if(!m.massNb)v=e.g-c.charge(e.val(clamp(e.m,l,h)));
            else for(int s=l;s<=h;){
                int k=c.bin(s),z=c.bin(s+c.O[i]);
                int end=min(h,min((k+1)*c.step-1,(z+1)*c.step-1-c.O[i]));
                int x=clamp(e.m,s,end);
                v=max(v,e.g-c.charge(e.val(x))+m.massActual(i,j,x));
                s=end+1;
            }
            best=max(best,v+m.price[i*m.nb+a]+m.price[off+j*m.nb+b]);
        }
        left=INT_MAX;right=-1;
    };
    for(int t=max(r.rl[i],r.rl[j]-1);t<=min(r.rh[i],r.rh[j]-1);t++){
        if(t<r.first||t>=n-1||r.l(i,t)>r.h(i,t)||r.l(j,t+1)>r.h(j,t+1))continue;
        int aa=m.rb(t),bb=m.rb(t+1);
        if(aa!=a||bb!=b){flush();a=aa;b=bb;}
        int l=max(r.l(i,t),r.l(j,t+1)-c.O[i]),h=min(r.h(i,t),r.h(j,t+1)-c.O[i]);
        if(l<=h){left=min(left,l);right=max(right,h);}
    }
    flush();return best;
}

enum class RebuildResult {abort,impossible,success};
template<class Model>
RebuildResult rebuildConditional(const Model&m,Assignment&a,Assignment&d,const bitset<Max>&active,
                                 int t,int S,int last,double end){
    if(t<=0||t>=n)return RebuildResult::abort;
    auto ranges=make_unique<ConditionalRanges>();
    if(!ranges->build(active,t,S,end))return RebuildResult::abort;
    auto A=make_shared<Matrix>(n+1),D=make_shared<Matrix>(n);
    for(int i:a.rows){
        if(sec()>end)return RebuildResult::abort;
        for(int j:a.cols){
            if(i==last){
                if(j==n||ranges->l(j,t)>ranges->h(j,t))continue;
                (*A)(i,j)=actualArc(m,i,j,S-c.O[i],t-1);
            }else (*A)(i,j)=conditionalArc(m,*ranges,i,j);
        }
    }
    for(int j:d.rows){
        if(sec()>end)return RebuildResult::abort;
        for(int k:d.cols)(*D)(j,k)=conditionalSlot(m,j,k,ranges->l(j,k),ranges->h(j,k));
    }
    if(sec()>end)return RebuildResult::abort;
    Assignment na=a,nd=d;
    na.matrix=A;na.overlay_row=-1;na.overlay.clear();A->prepare();
    nd.matrix=D;nd.overlay_row=-1;nd.overlay.clear();D->prepare();
    if(!na.solve_remaining()||!nd.solve_remaining())return RebuildResult::impossible;
    a=move(na);d=move(nd);return RebuildResult::success;
}
}
