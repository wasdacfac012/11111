#pragma once
#include "primal_model.hpp"

namespace astra_primal {
// A distinct dual model: synchronize the task's exact position group on
// both incident arcs and its task-position assignment. No cumulative-bucket
// price is used here; cumulative coordinates still price every arc mode.
struct RankJointModel {
    shared_ptr<const Matrix> arcMatrix,slotMatrix;
    Assignment arcInit,slotInit;
    vector<L> price,slope,shift;
    L constant=0,rootTop=0,mu=M;
    int H=0,nb=0,rankStep=1;
    bool trained=false;
    int massNb=0;
    vector<L> massPrice,massSlope,massShift;
    shared_ptr<const Matrix> massSlotBase;

    L massActual(int i,int j,int s)const{
        if(!massNb)return 0;
        int a=c.bin(s),b=c.bin(s+c.O[i]);
        return massPrice[i*massNb+a]+massPrice[(n+1)*massNb+j*massNb+b];
    }

    int rb(int t)const{return t<0||t>=n?0:t/rankStep;}

    template<class CB> void modes(const Edge&e,CB cb)const{
        int i=e.i,j=e.j;
        if(i==n){cb(0,rb(0),e.g-c.charge(e.val(0))+massActual(i,j,0));return;}
        if(j==n){int s=c.tot-c.O[i];cb(rb(n-1),0,e.g-c.charge(e.val(s))+massActual(i,j,s));return;}
        int begin[2*Max+2],end[2*Max+2],num=0;
        L values[2*Max+2];
        if(massNb){
            // Within each fixed cumulative bucket pair the exact convex
            // minimum is at clamp(e.m); full intervals are reused for all
            // rank buckets. Only clipped interval boundaries are recalculated.
            for(int s=e.lo;s<=e.hi;){
                int k=c.bin(s),h=c.bin(s+c.O[i]);
                int r=min(e.hi,min((k+1)*c.step-1,(h+1)*c.step-1-c.O[i]));
                begin[num]=s;end[num]=r;
                int x=clamp(e.m,s,r);values[num++]=e.g-c.charge(e.val(x))+massActual(i,j,x);
                s=r+1;
            }
        }
        auto maxCostWeight=[&](int l,int h){
            if(!massNb)return e.g-c.charge(e.val(clamp(e.m,l,h)));
            L top=-inf;
            // Contiguous interval intersections; all interior entries use
            // cached exact values. At most two partially clipped modes.
            for(int z=int(lower_bound(end,end+num,l)-end);z<num&&begin[z]<=h;++z){
                if(l<=begin[z]&&end[z]<=h)top=max(top,values[z]);
                else {
                    int s=clamp(e.m,max(l,begin[z]),min(h,end[z]));
                    top=max(top,e.g-c.charge(e.val(s))+massActual(i,j,s));
                }
            }
            return top;
        };
        int lo=INT_MAX,hi=-1,a=-1,b=-1;
        auto flush=[&](){
            if(lo<=hi)cb(a,b,maxCostWeight(lo,hi));
            lo=INT_MAX;hi=-1;
        };
        for(int t=max(Lo[i],Lo[j]-1);t<=min(Hi[i],Hi[j]-1);++t){
            int aa=rb(t),bb=rb(t+1);
            if(a!=aa||b!=bb){flush();a=aa;b=bb;}
            int l=max(graph.lo[i][t],graph.lo[j][t+1]-c.O[i]);
            int h=min(graph.hi[i][t],graph.hi[j][t+1]-c.O[i]);
            if(l<=h){lo=min(lo,l);hi=max(hi,h);}
        }
        flush();
    }
    void initSmooth(int width,const Match&base){
        opt.nk=(n+1)*nb;opt.z0=2*opt.nk;opt.q0=opt.z0+n+1;opt.r0=opt.q0+n;
        for(int i=0;i<n;i++)for(int j:post[i])if(Hi[i]>=Lo[j])opt.precedence.push_back({i,j});
        opt.dim=opt.r0+int(opt.precedence.size());opt.x.assign(opt.dim,0);
        for(int r=opt.r0;r<opt.dim;r++)opt.x[r]=.17;
        opt.f.resize(n+1);opt.good.resize(n);opt.credits.resize(n);
        for(int j=0;j<=n;j++)opt.x[opt.z0+j]=base.v[j]/Scale;
        for(int i=0;i<n;i++)for(int t=0;t<n;t++){
            bool ok=Lo[i]<=t&&t<=Hi[i]&&graph.lo[i][t]<=graph.hi[i][t];
            opt.good[i].emplace_back(ok?rb(t):1,ok?rb(t):0);
            opt.credits[i].push_back((massNb&&ok?(*massSlotBase)(i,t):c.credit(i,t))/Scale);
        }
        vector<char> seen(graph.edge.size());
        auto add=[&](const vector<int>&indices,int k){
            if(k<=0)return;
            auto list=indices;
            auto reduced=[&](int z){
                auto&e=graph.edge[z];
                return base.w[e.i][e.j]+base.u[e.i]+base.v[e.j];
            };
            if((int)list.size()>k){
                nth_element(list.begin(),list.begin()+k,list.end(),
                    [&](int i,int j){return reduced(i)>reduced(j);});
                list.resize(k);
            }
            for(int z:list)if(!seen[z]){
                seen[z]=1;auto &e=graph.edge[z];
                modes(e,[&](int a,int b,L val){
                    opt.f[e.i].push_back({e.i*nb+a,opt.nk+e.j*nb+b,opt.z0+e.j,float(val/Scale)});
                });
            }
        };
        for(int i=0;i<=n;++i){
            add(graph.row[i],i==n?n:width);
            add(graph.col[i],i==n?n:width/2+1);
        }
    }
    // Exact integer price validation, full unrestricted graph.
    void exactCheck(const vector<double>&x,Match&ar,Match&sl,vector<L>&p,vector<L>&sp,vector<L>&sh)const{
        int off=(n+1)*nb;
        p.assign(2*off,0);sp.assign(n,0);sh.assign(n,0);
        if(!x.empty()){
            for(int k=0;k<2*off;++k){
                if(!isfinite(x[k])||abs(x[k])>1e4)throw overflow_error("rank price");
                p[k]=llround(x[k]*Scale);
            }
            for(int r=opt.r0;r<opt.dim;++r){
                if(!isfinite(x[r])||abs(x[r])>100)throw overflow_error("rank precedence");
                auto [i,j]=opt.precedence[r-opt.r0];
                L lambda=llround(x[r]*x[r]*Scale/n);
                sp[i]-=lambda;sp[j]+=lambda;sh[i]-=lambda;
            }
        }
        for(int i=0;i<n;++i)for(int t=Lo[i];t<=Hi[i];++t)
            if(graph.lo[i][t]<=graph.hi[i][t]){
                int z=i*nb+rb(t);
                sl.w[i][t]=(massNb?(*massSlotBase)(i,t):c.credit(i,t))+sp[i]*t+sh[i]-p[z]-p[off+z];
            }
        for(auto&e:graph.edge){
            L val=-inf;
            modes(e,[&](int a,int b,L v){
                val=max(val,v+p[e.i*nb+a]+p[off+e.j*nb+b]);
            });
            ar.w[e.i][e.j]=val;
        }
        ar.solve();sl.solve();
    }
    bool build(const Seq&witness,L budgetMultiplier=M,double end=1.2,int width=8,int bins=0){
        H=witness.empty()?Q+85000*(n-1):Q+eval(witness).arcs.gain;H=max(1,H);mu=budgetMultiplier;
        nb=bins?bins:(n>=380?24:n>=260?32:n>=170?40:64);
        nb=min(nb,n);
        rankStep=(n+nb-1)/nb;
        int alpha=0;for(int i=0;i<n;++i)if(!job[i].tok)alpha=1;
        c.build(alpha,0,mu,H,nb);graph.build();
        constant=(T/M)*(mu-M)-downward(Z(T/M)*mu*c.C,capB);
        auto head=make_unique<Check>();head->verify({},-inf,false);
        rootTop=head->top;price.assign(2*(n+1)*nb,0);
        slope.assign(n,0);shift.assign(n,0);
        Match *a=&head->arcs,*d=&head->slot;
        auto fitA=make_unique<Match>(n+1),fitD=make_unique<Match>(n);
        if(width>0&&sec()<end-.06){
            initSmooth(width,head->arcs);
            opt.lbfgs(60,.024,end);
            opt.lbfgs(60,.005,end);
            if(sec()<end-.03)opt.lbfgs(60,.001,end);
            vector<L> p,sp,sh;
            exactCheck(opt.x,*fitA,*fitD,p,sp,sh);
            if(fitA->score+fitD->score<=rootTop){
                a=fitA.get();d=fitD.get();rootTop=a->score+d->score;price=move(p);
                slope=move(sp);shift=move(sh);trained=true;
            }
        }
        arcMatrix=JointModel::converted(*a);slotMatrix=JointModel::converted(*d);
        return JointModel::inherited(arcInit,arcMatrix,*a)&&JointModel::inherited(slotInit,slotMatrix,*d);
    }
    bool buildCombined(const Seq&witness,L budgetMultiplier=M,double end=1.8,int width=8,int bins=0){
        // Block-coordinate fit: find a cumulative price vector, freeze it,
        // then add rank-group prices. Exact full graph matching is re-solved
        // after the second stage; retain the stronger certified bound.
        JointModel mass;
        double now=sec(),mid=now+(end-now)*.48;
        int mb=n>=300?16:n>=160?24:40;
        if(!mass.build(witness,budgetMultiplier,mid,width,min(n,mb)))return false;
        H=mass.H;mu=mass.mu;constant=mass.constant;rootTop=mass.rootTop;
        massNb=mass.nb;massPrice=mass.price;massSlope=mass.slope;massShift=mass.shift;
        massSlotBase=mass.slotMatrix;
        arcMatrix=mass.arcMatrix;slotMatrix=mass.slotMatrix;arcInit=mass.arcInit;slotInit=mass.slotInit;
        nb=min(n,bins?bins:(n>=300?10:n>=160?14:24));rankStep=(n+nb-1)/nb;
        price.assign(2*(n+1)*nb,0);slope.assign(n,0);shift.assign(n,0);
        // Smooth::objective uses c.k to index its own price arrays. The
        // cumulative binning itself only uses c.step, which remains intact.
        c.k=nb;
        opt=Smooth{};
        if(width<=0||sec()>end-.08)return true;
        Match base(n+1);
        for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)
            base.w[i][j]=(*arcMatrix)(i,j)==astra_inc::FORBIDDEN?-inf:(*arcMatrix)(i,j);
        base.u=arcInit.u;base.v=arcInit.v;
        for(auto &x:base.u)x=-x;
        for(auto &x:base.v)x=-x;
        initSmooth(width,base);
        opt.lbfgs(60,.024,end);
        opt.lbfgs(60,.005,end);
        if(sec()<end-.03)opt.lbfgs(60,.001,end);
        Match fitA(n+1),fitD(n);vector<L>p,sp,sh;
        exactCheck(opt.x,fitA,fitD,p,sp,sh);
        if(fitA.score+fitD.score<=rootTop){
            rootTop=fitA.score+fitD.score;price=move(p);slope=move(sp);shift=move(sh);trained=true;
            arcMatrix=JointModel::converted(fitA);slotMatrix=JointModel::converted(fitD);
            return JointModel::inherited(arcInit,arcMatrix,fitA)&&JointModel::inherited(slotInit,slotMatrix,fitD);
        }
        return true;
    }
    L arcActual(int i,int j,int s_i,int t_i)const{
        if(graph.key[i][j]<0)return astra_inc::FORBIDDEN;
        auto &e=graph.edge[graph.key[i][j]];
        if(s_i<e.lo||s_i>e.hi)return astra_inc::FORBIDDEN;
        int a=i==n?0:rb(t_i),b=j==n?0:rb(t_i+1);
        return e.g-c.charge(e.val(s_i))+massActual(i,j,s_i)+price[i*nb+a]+price[(n+1)*nb+j*nb+b];
    }
    L slotActual(int j,int t,int s_j)const{
        if(t<Lo[j]||t>Hi[j]||s_j<graph.lo[j][t]||s_j>graph.hi[j][t])return astra_inc::FORBIDDEN;
        int b=rb(t),z=j*nb+b;
        L mass=0;
        if(massNb){
            int k=c.bin(s_j),u=j*massNb+k;
            mass=massSlope[j]*t+massShift[j]-massPrice[u]-massPrice[(n+1)*massNb+u];
        }
        return c.credit(j,t)+mass+slope[j]*t+shift[j]-price[z]-price[(n+1)*nb+z];
    }
    double ubScore(L rem)const{return (double)exact::ub(H,rem+constant)/T;}
};
inline L actualArc(const JointModel&m,int i,int j,int s,int /*t*/){return m.arcActual(i,j,s);}
inline L actualArc(const RankJointModel&m,int i,int j,int s,int t){return m.arcActual(i,j,s,t);}
}
