#pragma once
// Exact parametric maximum-weight assignment and warm arbitrary repricing.
// Standalone C++17, integer/dyadic-free rational breakpoints.
#include <algorithm>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
namespace paramap {
using I=long long;using Z=__int128_t;
inline constexpr Z INF=Z(1)<<125, BAD=-INF;
inline constexpr Z POT=Z(1)<<100;
inline constexpr I DISABLED=-(1LL<<60);
inline I narrow(Z x){
    if(x<std::numeric_limits<I>::min()||x>std::numeric_limits<I>::max())
        throw std::overflow_error("parametric scalar range");
    return I(x);
}
inline std::string show(Z x){
    if(!x)return "0";
    bool neg=x<0;if(neg)x=-x;
    std::string s;
    while(x){s.push_back('0'+x%10);x/=10;}
    if(neg)s.push_back('-');
    std::reverse(s.begin(),s.end());return s;
}
struct Ratio{
    I p=0,q=1; // nonnegative, normalized
    Ratio()=default;
    Ratio(I p_,I q_):p(p_),q(q_){
        if(p<0||q<=0)throw std::invalid_argument("bad nonnegative ratio");
        I g=std::gcd(p,q);p/=g;q/=g;
    }
    friend bool operator<(Ratio a,Ratio b){return Z(a.p)*b.q<Z(b.p)*a.q;}
    friend bool operator==(Ratio a,Ratio b){return a.p==b.p&&a.q==b.q;}
    I floor()const{return p/q;}
    I ceil()const{return p/q+(p%q!=0);}
};
struct Line{
    I w=0,c=0;
    Z at(Ratio t)const{return Z(w)*t.q+Z(c)*t.p;}
    Z at(I t)const{return Z(w)+Z(c)*t;}
};
inline Ratio crossing(Line a,Line b){
    if(b.c<=a.c||a.w<b.w)throw std::logic_error("invalid supporting line crossing");
    return Ratio(narrow(Z(a.w)-b.w),narrow(Z(b.c)-a.c));
}
struct Dynamic {
    int n=0;
    std::vector<Z> w,u,v;
    std::vector<int> mate,owner;
    Z score=0;
    int lastLoose=0;
    long long totalLoose=0,totalRows=0,updates=0;
    explicit Dynamic(int n_=0):n(n_){if(n<0||n>1000)throw std::invalid_argument("dynamic size");}
    Z weight(int i,int j)const{return w[std::size_t(i)*n+j];}
    // The old match can be arbitrary; vHint can be any bounded vector.
    // Every row is reset to its best value against the column prices, and
    // all old tight matching edges are retained. Only loose rows augment.
    bool reweight(std::vector<Z> nw,const std::vector<Z>*vHint=nullptr,
                  const std::vector<int>*mHint=nullptr){
        if(int(nw.size())!=n*n)throw std::invalid_argument("matrix dimension");
        std::vector<int> old=mHint?*mHint:mate;
        std::vector<Z> pv=vHint?*vHint:v;
        if(int(pv.size())!=n)pv.assign(n,0);
        if(int(old.size())!=n)old.assign(n,-1);
        // Any column hint is legitimate once row duals are rebuilt.
        // Clamp to maintain a provable int128 safety range.
        for(Z& x:pv)x=std::max(-POT,std::min(POT,x));
        for(Z x:nw)if(x!=BAD&&(x<-POT||x>POT))throw std::overflow_error("wide assignment range");
        w=std::move(nw);v=std::move(pv);
        u.assign(n,0);mate.assign(n,-1);owner.assign(n,-1);
        for(int i=0;i<n;i++){
            Z best=BAD;const Z* row=w.data()+std::size_t(i)*n;
            for(int j=0;j<n;j++)if(row[j]!=BAD)best=std::max(best,row[j]-v[j]);
            if(best==BAD)return false;
            u[i]=best;
            int j=old[i];
            if(j>=0&&j<n&&owner[j]<0&&row[j]!=BAD&&best+v[j]==row[j])
                mate[i]=j,owner[j]=i;
        }
        lastLoose=0;
        for(int i=0;i<n;i++)if(mate[i]<0){
            ++lastLoose;
            if(!augment(i))return false;
        }
        totalLoose+=lastLoose;totalRows+=n;updates++;
        score=0;
        for(int i=0;i<n;i++)score+=weight(i,mate[i]);
        return true;
    }
    bool augment(int root){
        std::vector<Z> slack(n,INF);
        std::vector<int> from(n,-1),tree;
        std::vector<unsigned char>seen(n,0);
        int i=root;tree.push_back(i);
        for(;;){
            const Z* row=w.data()+std::size_t(i)*n;
            int j=-1;Z delta=INF;
            for(int h=0;h<n;h++)if(!seen[h]){
                if(row[h]!=BAD){
                    Z r=u[i]+v[h]-row[h];
                    if(r<slack[h])slack[h]=r,from[h]=i;
                }
                if(slack[h]<delta)delta=slack[h],j=h;
            }
            if(j<0)return false;
            if(delta<0)throw std::logic_error("infeasible warm dual");
            if(delta){
                for(int x:tree)u[x]-=delta;
                for(int h=0;h<n;h++)if(seen[h])v[h]+=delta;
                else if(slack[h]!=INF)slack[h]-=delta;
            }
            if(owner[j]<0){
                while(j>=0){
                    int x=from[j];
                    if(x<0)throw std::logic_error("missing augmenting predecessor");
                    int old=mate[x];
                    mate[x]=j;owner[j]=x;j=old;
                }
                return true;
            }
            seen[j]=1;i=owner[j];tree.push_back(i);
        }
    }
    bool valid()const{
        if(int(mate.size())!=n||int(owner.size())!=n||int(u.size())!=n||int(v.size())!=n)return false;
        Z s=0;
        for(int i=0;i<n;i++){
            int j=mate[i];if(j<0||j>=n||owner[j]!=i||weight(i,j)==BAD||u[i]+v[j]!=weight(i,j))return false;
            s+=weight(i,j);
            for(int k=0;k<n;k++)if(weight(i,k)!=BAD&&u[i]+v[k]<weight(i,k))return false;
        }
        return s==score;
    }
    // Switch to another optimal matching of the SAME weights given by a
    // tight-graph oracle. Both main duals remain valid.
    void adopt(const std::vector<int>& m){
        if(int(m.size())!=n)throw std::invalid_argument("adopt dimension");
        mate=m;owner.assign(n,-1);
        for(int i=0;i<n;i++){
            int j=mate[i];
            if(j<0||j>=n||owner[j]>=0||weight(i,j)==BAD||u[i]+v[j]!=weight(i,j))
                throw std::logic_error("not a tight perfect matching");
            owner[j]=i;
        }
    }
};
struct Problem{
    int n;
    std::vector<I> base,coef; // DISABLED in base is a true absent edge
    Dynamic ap,face;
    Ratio last;
    bool have=false;
    long long faceSolves=0,allSlopeSolves=0;
    Problem(int n_,std::vector<I> w,std::vector<I> c)
        :n(n_),base(std::move(w)),coef(std::move(c)),ap(n),face(n){
        if(n<1||n>1000||int(base.size())!=n*n||base.size()!=coef.size())
            throw std::invalid_argument("parametric problem size");
        for(std::size_t k=0;k<base.size();k++)if(base[k]!=DISABLED){
            if(base[k]<-40000000000000LL||base[k]>40000000000000LL||
                coef[k]<-1000000000LL||coef[k]>1000000000LL)
                throw std::overflow_error("parametric coefficient range");
        }
    }
    Line line(const std::vector<int>& m)const{
        Z w=0,c=0;
        for(int i=0;i<n;i++){auto k=std::size_t(i)*n+m[i];w+=base[k];c+=coef[k];}
        return {narrow(w),narrow(c)};
    }
    Line evaluate(Ratio r,bool lex=false){
        std::vector<Z> nw(base.size(),BAD);
        for(std::size_t k=0;k<base.size();k++)if(base[k]!=DISABLED)
            nw[k]=Z(base[k])*r.q+Z(coef[k])*r.p;
        std::vector<Z> hint;
        if(have){
            hint=ap.v;
            // Rescale previous scalarization economics when q changes.
            for(Z& x:hint){
                Z div=x/last.q,rem=x%last.q;
                if(div>POT/r.q)x=POT;
                else if(div<-POT/r.q)x=-POT;
                else x=std::max(-POT,std::min(POT,div*r.q+rem*r.q/last.q));
            }
        }
        if(!ap.reweight(std::move(nw),have?&hint:nullptr))
            throw std::logic_error("no perfect matching");
        have=true;last=r;
        return lex?right():line(ap.mate);
    }
    Line right(){
        // Direction maximization on current scalar-optimal equality graph.
        std::vector<Z> nw(base.size(),BAD);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            auto k=std::size_t(i)*n+j;
            if(ap.w[k]!=BAD&&ap.w[k]==ap.u[i]+ap.v[j])nw[k]=coef[k];
        }
        if(!face.reweight(std::move(nw),nullptr,&ap.mate))
            throw std::logic_error("empty optimal face");
        ++faceSolves;
        ap.adopt(face.mate);
        return line(ap.mate);
    }
    Line maxSlope(){
        Dynamic g(n);std::vector<Z> nw(base.size(),BAD);
        for(std::size_t k=0;k<base.size();k++)if(base[k]!=DISABLED)nw[k]=coef[k];
        if(!g.reweight(std::move(nw)))throw std::logic_error("max slope infeasible");
        ++allSlopeSolves;
        // Among maximal direction slopes choose best base intercept.
        Dynamic h(n);nw.assign(base.size(),BAD);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            auto k=std::size_t(i)*n+j;
            if(g.w[k]!=BAD&&g.u[i]+g.v[j]==g.w[k])nw[k]=base[k];
        }
        if(!h.reweight(std::move(nw),nullptr,&g.mate))throw std::logic_error("max slope face");
        ++allSlopeSolves;
        return line(h.mate);
    }
    // At lambda=0, after evaluate(0,true), the two duals give a
    // feasible linear dual ray until the first non-tight edge tightens.
    // This is a certified LOWER bound on first objective breakpoint,
    // not in general equality (dual ray itself may need to change).
    std::optional<Ratio> rayAtZero()const{
        if(!have||last.p||face.mate!=ap.mate)throw std::logic_error("ray requires zero lex oracle");
        std::optional<Ratio> b;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            auto k=std::size_t(i)*n+j;if(base[k]==DISABLED)continue;
            Z rise=Z(coef[k])-face.u[i]-face.v[j];
            if(rise<=0)continue;
            Z slack=ap.u[i]+ap.v[j]-base[k];
            Ratio r(narrow(slack),narrow(rise));
            if(!b||r<*b)b=r;
        }
        return b;
    }
};
inline Line add(Line a,Line b){return {narrow(Z(a.w)+b.w),narrow(Z(a.c)+b.c)};}
struct Event{Ratio lambda;Line line;int oracles;};
struct Result{
    bool complete=false,unbounded=false;
    bool hasFirst=false;
    Ratio first,continuous;
    std::optional<Ratio> ray;
    Line zero,asymptote;
    Z bestInteger=0;
    I bestLambda=0;
    int oracles=0,faces=0,events=0;
    std::vector<Event> trace;
};
struct Solver{
    std::vector<Problem> problems;
    int oracles=0,faces=0,integerCalls=0;
    explicit Solver(std::vector<Problem> p):problems(std::move(p)){}
    Line evaluate(Ratio r,bool lex=false){
        Line ans;
        for(auto& p:problems)ans=add(ans,p.evaluate(r,lex));
        ++oracles;
        if(lex)++faces;
        return ans;
    }
    Line right(){
        Line ans;for(auto& p:problems)ans=add(ans,p.right());
        ++faces;return ans;
    }
    Line maxSlope(){
        Line z;for(auto&p:problems)z=add(z,p.maxSlope());return z;
    }
    std::optional<Ratio> rayAtZero()const{
        std::optional<Ratio> r;
        for(auto&p:problems){auto b=p.rayAtZero();if(b&&(!r||*b<*r))r=b;}
        return r;
    }
    Result minimize(int oracleCap=1000,std::function<bool()> stop=[](){return false;}){
        Result out;out.zero=evaluate({},true);out.bestInteger=out.zero.w;out.ray=rayAtZero();
        Line cur=out.zero;Ratio at;
        out.trace.push_back({at,cur,oracles});
        std::vector<I> tested{0};
        auto exhausted=[&](){return oracles>=oracleCap||stop();};
        auto consider=[&](I lam)->bool{
            if(std::find(tested.begin(),tested.end(),lam)!=tested.end())return true;
            if(exhausted())return false;
            auto z=evaluate(Ratio(lam,1));integerCalls++;tested.push_back(lam);
            if(z.at(lam)<out.bestInteger){out.bestInteger=z.at(lam);out.bestLambda=lam;}
            return true;
        };
        if(cur.c>=0){out.complete=true;return finalize(out);}
        out.asymptote=maxSlope();
        if(out.asymptote.c<0){out.complete=true;out.unbounded=true;return finalize(out);}
        while(cur.c<0&&!exhausted()){
            if(out.asymptote.c<=cur.c)throw std::logic_error("negative maximal slope");
            Ratio b=crossing(cur,out.asymptote);
            if(!(at<b))throw std::logic_error("nonincreasing parametric breakpoint");
            bool found=false;
            while(!exhausted()){
                Line e=evaluate(b);
                Z val=e.at(b),old=cur.at(b);
                if(val<old)throw std::logic_error("parametric oracle below supporting line");
                if(val==old){
                    // This ratio is both feasible for old line and tied
                    // with a strictly higher-slope line used to form it.
                    Line next=right();
                    if(next.at(b)!=old||next.c<=cur.c)
                        throw std::logic_error("right derivative at breakpoint");
                    cur=next;at=b;found=true;
                    ++out.events;out.trace.push_back({at,cur,oracles});
                    if(!out.hasFirst){out.hasFirst=true;out.first=at;}
                    if(at.q==1){
                        I lam=at.p;tested.push_back(lam);
                        if(old<out.bestInteger){out.bestInteger=old;out.bestLambda=lam;}
                    }
                    break;
                }
                if(e.c<=cur.c)throw std::logic_error("violating supporting line slope");
                Ratio next=crossing(cur,e);
                if(!(at<next&&next<b))throw std::logic_error("Dinkelbach ratio did not descend");
                b=next;
            }
            if(!found)break;
            bool left=consider(at.floor());
            if(cur.c>=0){
                bool rightOK=consider(at.ceil());
                if(left&&rightOK){out.complete=true;out.continuous=at;}
                break;
            }
            // The floor point is safe progress; a final integer optimum
            // is claimed only after bracketing the continuous minimizer.
        }
        return finalize(out);
    }
    // Cutting-plane intersection of a known negative-slope support and
    // a known nonnegative-slope support. Finds a continuous minimizer
    // directly, without walking the envelope breakpoints.
    Result minimizeBracket(int oracleCap=1000,std::function<bool()> stop=[](){return false;}){
        Result out;out.zero=evaluate({},true);out.bestInteger=out.zero.w;out.ray=rayAtZero();
        out.trace.push_back({{},out.zero,oracles});
        if(out.zero.c>=0){out.complete=true;return finalize(out);}
        out.asymptote=maxSlope();
        if(out.asymptote.c<0){out.complete=true;out.unbounded=true;return finalize(out);}
        Line lo=out.zero,hi=out.asymptote;
        auto exhausted=[&](){return oracles>=oracleCap||stop();};
        std::vector<std::pair<I,Z>> tested{{0,out.zero.w}};
        auto saveInteger=[&](I lam,Z val){
            tested.push_back({lam,val});
            if(val<out.bestInteger){out.bestInteger=val;out.bestLambda=lam;}
        };
        auto consider=[&](I lam){
            for(auto v:tested)if(v.first==lam)return true;
            if(exhausted())return false;
            auto z=evaluate(Ratio(lam,1));++integerCalls;saveInteger(lam,z.at(lam));return true;
        };
        while(!exhausted()){
            Ratio x=crossing(lo,hi);
            Line z=evaluate(x);
            out.trace.push_back({x,z,oracles});
            if(x.q==1)saveInteger(x.p,z.at(x.p));
            Z support=lo.at(x);
            if(hi.at(x)!=support||z.at(x)<support)
                throw std::logic_error("invalid support-line intersection");
            if(z.at(x)==support||z.c==0){
                out.continuous=x;
                bool l=consider(x.floor()),r=consider(x.ceil());
                out.complete=l&&r;
                break;
            }
            if(z.c<0)lo=z;else hi=z;
        }
        return finalize(out);
    }
    Result finalize(Result r)const{
        r.oracles=oracles;r.faces=faces;return r;
    }
};
} // namespace paramap
