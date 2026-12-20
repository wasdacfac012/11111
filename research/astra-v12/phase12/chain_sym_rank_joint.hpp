#pragma once
#include "primal_model.hpp"
#include "chain_regret_rank.hpp"
#include "chain_regret_sym.hpp"

namespace astra_chainrank {
using namespace astra_primal;
// Symmetric forward+suffix regret variant of rank-synchronized double assignment.
// identity. beta=1: all regret charged to the two incident physical arcs
// (half to either end), never added to the Smith/cumulative identity.
struct ChainRankJointModel {
    const chainpair::Model *chain=nullptr;
    unique_ptr<chainpair::RegretArcModel> regret;
    shared_ptr<const Matrix> arcMatrix,slotMatrix;
    Assignment arcInit,slotInit;
    vector<L> price,slope,shift;
    vector<uint32_t> offset;
    vector<uint16_t> code;
    vector<L> val;
    vector<char> slotOK;
    int H=0,nb=0,rankStep=1;
    L mu=M,constant=0,rootTop=0,unpricedTop=0;
    bool trained=false;
    int rb(int t)const{return t<0||t>=n?0:t/rankStep;}
    L benefit(int i,int j)const{return upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;}
    L costHalf(I64 x)const{return downward(Z(T/M)*mu*x,4*capB);}
    static int id(int i,int j){return i*(n+1)+j;}
    // O(number of consumed hull segments + number of grouped rank modes):
    // all convex minimizers for consecutive disjoint rank intervals occur
    // in nondecreasing order. Evaluate a partial segment with a single
    // outward-rounded division, without accumulating rounding error.
    struct Cursor {
        const chainpair::RegretRankHull *h;
        int pos,seg=0;I64 base;
        explicit Cursor(const chainpair::RegretRankHull& x):h(&x),pos(x.low),base(x.base){}
        I64 at(int q){
            if(!h->possible||q<pos||q>h->high)return routing::INF;
            while(seg<(int)h->segments.size()&&pos+h->segments[seg].len<=q){
                auto e=h->segments[seg++];pos+=e.len;base+=e.rise;
            }
            if(seg==(int)h->segments.size())return base;
            auto e=h->segments[seg];Z z=Z(e.rise)*(q-pos);
            return max<I64>(0,base+I64(z/e.len-(z%e.len<0)));
        }
    };
    void addMode(int a,int b,L w){
        code.push_back(uint16_t(a*64+b));val.push_back(w);
    }
    template<class CB> void modes(int i,int j,CB cb)const{
        int z=id(i,j);
        for(uint32_t k=offset[z];k<offset[z+1];++k)cb(code[k]/64,code[k]%64,val[k]);
    }
    bool generate(Match& baseA,Match& baseD,double end){
        chainpair::RegretRankModel rr(*regret);
        int edges=0;for(I64 e:regret->edge)edges+=e<routing::INF;
        // The maximum number of adjacent-rank groups is 2*nb−1; reserve
        // once, so vector growth cannot transiently double peak memory.
        size_t reserve=size_t(edges)*min(n,2*nb-1);
        if(reserve>13500000)return false;
        code.reserve(reserve);val.reserve(reserve);
        offset.resize((n+1)*(n+1)+1);
        for(int i=0;i<=n;++i){
            if(sec()>end)return false;
            for(int j=0;j<=n;++j){
                int z=id(i,j);offset[z]=val.size();
                I64 e=regret->cost(i,j);if(e>=routing::INF)continue;
                L g=benefit(i,j),best=-inf;
                if(i==n||j==n){
                    int a=i==n?0:rb(n-1),b=j==n?0:rb(0);
                    best=g-costHalf(e);addMode(a,b,best);
                }else{
                    auto h=rr.arc(i,j);
                    if(!h.possible)continue;
                    int l=max({Lo[i],Lo[j]-1,h.low}),r=min({Hi[i],Hi[j]-1,h.high});
                    Cursor cur(h);
                    for(int t=l;t<=r;){
                        int a=rb(t),b=rb(t+1);
                        int endt=min({r,(a+1)*rankStep-1,(b+1)*rankStep-2});
                        I64 z=cur.at(clamp(h.bottom,t,endt));
                        if(z<routing::INF){
                            L w=g-costHalf(z);addMode(a,b,w);best=max(best,w);
                        }
                        t=endt+1;
                    }
                }
                baseA.w[i][j]=best;
            }
        }
        offset.back()=val.size();
        slotOK.assign(n*n,0);
        for(int j=0;j<n;++j){
            if(sec()>end)return false;
            auto h=rr.slot(j);if(!h.possible)continue;
            for(int t=max(Lo[j],h.low);t<=min(Hi[j],h.high);++t){
                slotOK[j*n+t]=1;baseD.w[j][t]=0;
            }
        }
        return true;
    }
    void initSmooth(int width,const Match&base){
        // Reuse V11's entropy-smoothed row/column decomposition with
        // singleton rank groups; no mass-based cost or prices are reused.
        c.k=nb;
        opt=Smooth{};
        opt.nk=(n+1)*nb;opt.z0=2*opt.nk;opt.q0=opt.z0+n+1;opt.r0=opt.q0+n;
        for(int i=0;i<n;i++)for(int j:post[i])if(Hi[i]>=Lo[j])opt.precedence.push_back({i,j});
        opt.dim=opt.r0+int(opt.precedence.size());
        opt.x.assign(opt.dim,0);for(int r=opt.r0;r<opt.dim;++r)opt.x[r]=.17;
        opt.f.resize(n+1);opt.good.resize(n);opt.credits.resize(n);
        for(int j=0;j<=n;++j)opt.x[opt.z0+j]=base.v[j]/Scale;
        for(int i=0;i<n;++i)for(int t=0;t<n;++t){
            bool ok=slotOK[i*n+t];
            opt.good[i].emplace_back(ok?rb(t):1,ok?rb(t):0);opt.credits[i].push_back(0);
        }
        vector<char> seen((n+1)*(n+1));
        auto reduced=[&](int i,int j){return base.w[i][j]+base.u[i]+base.v[j];};
        auto add=[&](int i,int j){
            int z=id(i,j);if(seen[z])return;seen[z]=1;
            modes(i,j,[&](int a,int b,L w){
                opt.f[i].push_back({i*nb+a,opt.nk+j*nb+b,opt.z0+j,float(w/Scale)});
            });
        };
        for(int i=0;i<=n;++i){
            vector<int> row,col;
            for(int j=0;j<=n;++j){
                if(base.w[i][j]!=-inf)row.push_back(j);
                if(base.w[j][i]!=-inf)col.push_back(j);
            }
            int r=i==n?n:width,l=i==n?n:width/2+1;
            if((int)row.size()>r){
                nth_element(row.begin(),row.begin()+r,row.end(),[&](int a,int b){return reduced(i,a)>reduced(i,b);});
                row.resize(r);
            }
            if((int)col.size()>l){
                nth_element(col.begin(),col.begin()+l,col.end(),[&](int a,int b){return reduced(a,i)>reduced(b,i);});
                col.resize(l);
            }
            for(int j:row)add(i,j);
            for(int j:col)add(j,i);
        }
    }
    void exactCheck(const vector<double>& x,Match& A,Match& D,
                    vector<L>&p,vector<L>&sl,vector<L>&sh)const{
        int off=(n+1)*nb;p.assign(2*off,0);sl.assign(n,0);sh.assign(n,0);
        if(!x.empty()){
            for(int i=0;i<2*off;++i){
                if(!isfinite(x[i])||abs(x[i])>1e4)throw overflow_error("chain rank price");
                p[i]=llround(x[i]*Scale);
            }
            // Dummy has no slot factor. Its incident prices must vanish
            // for the true route cancellation proof, even for an arbitrary
            // external vector passed to exactCheck.
            for(int b=0;b<nb;++b)p[n*nb+b]=p[off+n*nb+b]=0;
            for(int r=opt.r0;r<opt.dim;++r){
                if(!isfinite(x[r])||abs(x[r])>100)throw overflow_error("chain precedence price");
                auto [i,j]=opt.precedence[r-opt.r0];
                L lam=llround(x[r]*x[r]*Scale/n);
                sl[i]-=lam;sl[j]+=lam;sh[i]-=lam;
            }
        }
        for(int i=0;i<=n;++i)for(int j=0;j<=n;++j){
            L w=-inf;
            modes(i,j,[&](int a,int b,L v){w=max(w,v+p[i*nb+a]+p[off+j*nb+b]);});
            A.w[i][j]=w;
        }
        for(int i=0;i<n;++i)for(int t=Lo[i];t<=Hi[i];++t)if(slotOK[i*n+t]){
            int z=i*nb+rb(t);
            D.w[i][t]=sl[i]*t+sh[i]-p[z]-p[off+z];
        }
        A.solve();D.solve();
    }
    bool build(const chainpair::Model&m,const Seq&witness,L budgetMultiplier=M,
               double end=1.8,int width=8,int bins=24){
        chain=&m;H=witness.empty()?Q+85000*(n-1):Q+eval(witness).arcs.gain;
        H=max(1,H);mu=budgetMultiplier;nb=min({n,bins,64});rankStep=(n+nb-1)/nb;
        regret=make_unique<chainpair::RegretArcModel>(chainpair::SymmetricRegretArcModel(m));
        I64 C=m.initialRemaining+fixedBill;
        constant=(T/M)*(mu-M)-downward(Z(T/M)*mu*C,capB);
        auto a=make_unique<Match>(n+1),d=make_unique<Match>(n);
        if(!generate(*a,*d,end-.08))return false;
        a->solve();d->solve();
        rootTop=unpricedTop=a->score+d->score;
        price.assign(2*(n+1)*nb,0);slope.assign(n,0);shift.assign(n,0);
        if(width>0&&sec()<end-.06){
            initSmooth(width,*a);
            opt.lbfgs(60,.024,end);
            opt.lbfgs(60,.005,end);
            if(sec()<end-.03)opt.lbfgs(60,.001,end);
            auto na=make_unique<Match>(n+1),nd=make_unique<Match>(n);
            vector<L> p,sl,sh;exactCheck(opt.x,*na,*nd,p,sl,sh);
            if(na->score+nd->score<=rootTop){
                rootTop=na->score+nd->score;
                price=move(p);slope=move(sl);shift=move(sh);
                a=move(na);d=move(nd);trained=true;
            }
        }
        arcMatrix=JointModel::converted(*a);slotMatrix=JointModel::converted(*d);
        return JointModel::inherited(arcInit,arcMatrix,*a)&&JointModel::inherited(slotInit,slotMatrix,*d);
    }
    I64 taskRegret(int j,const vector<int>&q)const{return regret->actualTask(j,q);}
    L arcActual(int i,int j,int t,I64 ri,I64 rj)const{
        if(ri>=routing::INF||rj>=routing::INF)return astra_inc::FORBIDDEN;
        int a=i==n?0:rb(t),b=j==n?0:rb(t+1);
        return benefit(i,j)-costHalf(ri+rj)+price[i*nb+a]+price[(n+1)*nb+j*nb+b];
    }
    L slotActual(int j,int t)const{
        if(t<0||t>=n||!slotOK[j*n+t])return astra_inc::FORBIDDEN;
        int z=j*nb+rb(t);
        return slope[j]*t+shift[j]-price[z]-price[(n+1)*nb+z];
    }
    L conditionalArc(int i,int j,int first,const vector<int>&q)const{
        if(regret->cost(i,j)>=routing::INF)return astra_inc::FORBIDDEN;
        if(j==n){
            return benefit(i,j)-costHalf(regret->cost(i,j))+price[i*nb+rb(n-1)]+price[(n+1)*nb+j*nb];
        }
        chainpair::RegretRankModel rm(*regret);auto h=rm.arc(i,j,&q);
        if(!h.possible)return astra_inc::FORBIDDEN;
        int l=max({first,Lo[i],Lo[j]-1,h.low}),r=min({Hi[i],Hi[j]-1,h.high});
        L best=astra_inc::FORBIDDEN,g=benefit(i,j);Cursor cur(h);
        for(int t=l;t<=r;){
            int a=rb(t),b=rb(t+1),end=min({r,(a+1)*rankStep-1,(b+1)*rankStep-2});
            I64 z=cur.at(clamp(h.bottom,t,end));
            if(z<routing::INF)best=max(best,g-costHalf(z)+price[i*nb+a]+price[(n+1)*nb+j*nb+b]);
            t=end+1;
        }
        return best;
    }
    double ubScore(L v)const{return (double)exact::ub(H,v+constant)/T;}
};
}
