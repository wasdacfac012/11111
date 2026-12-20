#pragma once
// Standalone V12 primal support; original user-provided V11 bound tool is
// included with renamed entrypoint and is not modified.
#define main astra_v11_bound_entrypoint
#include "../old/AstraJoint.cpp"
#undef main
#include "incremental_assignment.hpp"

namespace astra_primal {
using namespace routing;
using astra_inc::Assignment;
using astra_inc::Matrix;

inline I64 pairMin[Max][Max];
inline I64 rootLower=0;
inline void initPairCost() {
    rootLower=fixedBill;
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
        I64 ij=job[i].tok*job[j].fee,ji=job[j].tok*job[i].fee;
        I64 mn= (preds[j][i]||Hi[i]<=Lo[j])?ij:
                (preds[i][j]||Hi[j]<=Lo[i])?ji:min(ij,ji);
        pairMin[i][j]=pairMin[j][i]=mn;rootLower+=mn;
    }
}
struct PairBudget {
    I64 lower=rootLower;
    vector<I64> left,right;
    bitset<Max> active;
    PairBudget():left(n,0),right(n,0) {
        for(int i=0;i<n;++i) {
            active.set(i);
            for(int j=0;j<n;++j) if(i!=j) {
                left[i]+=job[i].tok*job[j].fee-pairMin[i][j];
                right[i]+=job[j].tok*job[i].fee-pairMin[i][j];
            }
        }
    }
    I64 next(int j,bool fromLeft=true)const{return lower+(fromLeft?left[j]:right[j]);}
    void take(int j,bool fromLeft=true){
        lower=next(j,fromLeft);active.reset(j);
        for(int k=0;k<n;++k) if(active[k]){
            left[k]-=job[k].tok*job[j].fee-pairMin[k][j];
            right[k]-=job[j].tok*job[k].fee-pairMin[k][j];
        }
    }
};

// Prefix and suffix deletion preserve interval-matching feasibility exactly.
// Precedence-tightened windows can always be sorted into a topological matching.
inline int criticalLeft(const bitset<Max>& active,int t,int last=n-1) {
    int counts[Max]={};
    for(int j=0;j<n;j++) if(active[j]) ++counts[min(last,Hi[j])];
    int sum=0;
    for(int h=t;h<=last;++h){sum+=counts[h];if(sum>=h-t+1)return h;}
    return last;
}
inline int criticalRight(const bitset<Max>& active,int t,int first=0) {
    int counts[Max]={};
    for(int j=0;j<n;j++) if(active[j]) ++counts[max(first,Lo[j])];
    int sum=0;
    for(int h=t;h>=first;--h){sum+=counts[h];if(sum>=t-h+1)return h;}
    return first;
}

struct JointModel {
    shared_ptr<const Matrix> arcMatrix,slotMatrix;
    Assignment arcInit,slotInit;
    vector<L> price,slope,shift;
    L constant=0, rootTop=0,mu=M;
    int H=0,nb=0;
    bool trained=false;
    static shared_ptr<const Matrix> converted(const Match& a){
        auto out=make_shared<Matrix>(a.n);
        for(int i=0;i<a.n;++i) for(int j=0;j<a.n;++j)
            (*out)(i,j)=a.w[i][j]==-inf?astra_inc::FORBIDDEN:a.w[i][j];
        return out;
    }
    static bool inherited(Assignment& dest,shared_ptr<const Matrix> W,const Match& src) {
        vector<L> u=src.u,v=src.v;
        for(auto &z:u)z=-z;
        for(auto &z:v)z=-z;
        return dest.init(W,src.mate,u,v);
    }
    bool build(const Seq& witness,L budgetMultiplier=M,double end=1.2,int width=8,int bins=0){
        // Root price fitting is heuristic. The subsequent exact assignment
        // weights use outward rounding as in V11, regardless of fitting quality.
        H=witness.empty()?Q+85000*(n-1):Q+eval(witness).arcs.gain;
        H=max(1,H);mu=budgetMultiplier;
        nb=bins?bins:(n>=380?24:n>=260?40:n>=170?64:112);
        int alpha=0;for(int i=0;i<n;++i)if(!job[i].tok)alpha=1;
        c.build(alpha,0,mu,H,nb);
        graph.build();
        constant=(T/M)*(mu-M)-downward(Z(T/M)*mu*c.C,capB);
        auto head=make_unique<Check>();head->verify({},-inf,false);
        unique_ptr<Check> best=move(head);
        vector<double> x;
        if(width>0&&sec()<end-.08) {
            opt.build(width,best->arcs);
            opt.lbfgs(60,.024,end);
            opt.lbfgs(60,.005,end);
            if(sec()<end-.03)opt.lbfgs(60,.001,end);
            auto out=make_unique<Check>();
            out->verify(opt.x,-inf,false);
            // Keep both matrices from the same pricing vector.
            if(out->top<=best->top) {
                best=move(out);x=opt.x;trained=true;
            }
        }
        price=best->cost;rootTop=best->top;
        slope.assign(n,0);shift.assign(n,0);
        if(!x.empty())for(int r=opt.r0;r<opt.dim;++r){
            auto [i,j]=opt.precedence[r-opt.r0];
            L lambda=llround(x[r]*x[r]*Scale/n);
            slope[i]-=lambda;slope[j]+=lambda;shift[i]-=lambda;
        }
        arcMatrix=converted(best->arcs);slotMatrix=converted(best->slot);
        return inherited(arcInit,arcMatrix,best->arcs)&&inherited(slotInit,slotMatrix,best->slot);
    }
    L arcActual(int i,int j,int s_i)const{
        if(graph.key[i][j]<0)return astra_inc::FORBIDDEN;
        auto &e=graph.edge[graph.key[i][j]];int k=c.bin(s_i),h=c.bin(s_i+c.O[i]);
        if(k<0||h>=nb||s_i<e.lo||s_i>e.hi)return astra_inc::FORBIDDEN;
        return e.g-c.charge(e.val(s_i))+price[i*nb+k]+price[(n+1)*nb+j*nb+h];
    }
    L slotActual(int j,int t,int s_j)const{
        if(t<Lo[j]||t>Hi[j]||s_j<graph.lo[j][t]||s_j>graph.hi[j][t])return astra_inc::FORBIDDEN;
        int h=c.bin(s_j);
        return c.credit(j,t)+slope[j]*t+shift[j]-price[j*nb+h]-price[(n+1)*nb+j*nb+h];
    }
    double ubScore(L rem)const{
        return (double)exact::ub(H,rem+constant)/T;
    }
};

inline double score(const Sol&s){
    if(s.bill>capB)return 0;
    double den=Q+100000.0*(n-1);
    return 100.0*(den>0?(Q+s.arcs.gain)/den:1.)*exp(-s.bill*invB-s.arcs.risk/500000.);
}
inline bool legal(const Seq&p){return int(p.size())==n&&eval(p).bill<=capB;}
}
