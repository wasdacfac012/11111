#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

// Exact rank-resource relaxation for singleton/full-window/no-precedence
// routes, where every fee is positive. Standalone, no dependencies on V12.
// Input domain: n<=500, 0<=output<=50000, 1<=fee<=10000.
// All monetary/state arithmetic within signed 64 bits; rational order uses
// __int128, never floating point. The result is a relaxation of routing,
// not a solution of the full TSP.
namespace astra_singleton_rank {
using I64=std::int64_t;
using Wide=__int128_t;
struct Job { I64 o,p; };
struct Group { int l,h; };
struct Rational {
    I64 a,b;
    bool operator<(Rational y)const{return Wide(a)*y.b<Wide(y.a)*b;}
    bool operator==(Rational y)const{return Wide(a)*y.b==Wide(y.a)*b;}
};
struct Fenwick {
    int n; std::vector<I64> os,ps;
    explicit Fenwick(int n):n(n),os(n+1),ps(n+1){}
    void inc(int pos,I64 o,I64 p){for(int z=pos+1;z<=n;z+=z&-z)os[z]+=o,ps[z]+=p;}
    Job prefix(int len)const{Job ret{0,0};for(int z=len;z;z-=z&-z)ret.o+=os[z],ret.p+=ps[z];return ret;}
};
inline std::vector<Group> rank_bins(int n,int bins){
    if(bins<=0)throw std::invalid_argument("positive bins required");
    int step=(n+bins-1)/bins;std::vector<Group> G;
    for(int t=0;t<n-1;){
        int a=t/step,b=(t+1)/step;
        int h=std::min({n-2,(a+1)*step-1,(b+1)*step-2});
        G.push_back({t,h});t=h+1;
    }
    return G;
}
class Model {
    struct Event {Rational x; int i,j;};
    // A query per unordered pair; reverse arcs share their entire convex
    // cost function except for the antisymmetric direct-pair term.
    int n_=0,g_=0;
    std::vector<Job> jobs_;
    std::vector<Group> groups_;
    std::vector<I64> base_,out_,in_,values_;
    std::vector<int> rankGroup_;
    int index(int i,int j)const{
        if(i>j)std::swap(i,j);
        return i*(2*n_-i-1)/2+j-i-1;
    }
    I64 d(int i,int j)const{return jobs_[i].o*jobs_[j].p-jobs_[j].o*jobs_[i].p;}
    static bool byR(const Event&a,const Event&b){return a.x<b.x;}
public:
    int n()const{return n_;}
    int groups()const{return g_;}
    const std::vector<Group>& intervals()const{return groups_;}
    I64 start(int i)const{return out_.at(i);}
    I64 end(int i)const{return in_.at(i);}
    I64 pair_min()const{return std::accumulate(base_.begin(),base_.end(),I64(0));}
    // Cost corresponding to entry/exit endpoint symmetric regret; divide
    // dummy-tour sum by 4 in the true cost lower bound.
    I64 cost(int i,int j,int mode)const{
        assert(i!=j&&i>=0&&j>=0&&i<=n_&&j<=n_);
        if(i==n_)return start(j);
        if(j==n_)return end(i);
        assert(mode>=0&&mode<g_);
        return values_[size_t(index(i,j))*g_+mode]+d(i,j);
    }
    int mode_at(int t)const{return rankGroup_.at(t);}
    I64 at_rank(int i,int j,int t)const{return cost(i,j,mode_at(t));}
    const std::vector<I64>& raw()const{return values_;}
    // Groups may overlap and omit ranks. Default bins cover each rank
    // exactly once. mode_at is valid only for a covered rank; overlapping
    // groups map to the last group and are not intended for that function.
    bool build(const std::vector<Job>&jobs,const std::vector<Group>&groups){
        n_=jobs.size();g_=groups.size();jobs_=jobs;groups_=groups;
        if(n_<1||n_>500)throw std::invalid_argument("n outside model");
        for(auto q:jobs)if(q.o<0||q.o>50000||q.p<1||q.p>10000)
            throw std::invalid_argument("job outside model");
        size_t N=size_t(n_)*(n_-1)/2;
        if(N*size_t(g_)>16000000) return false; // under 256 MiB
        out_.assign(n_,0);in_.assign(n_,0);base_.assign(n_,0);
        rankGroup_.assign(n_-1,-1);
        for(int k=0;k<g_;++k){
            auto g=groups[k];if(g.l<0||g.h<g.l||g.h>=n_-1)throw std::invalid_argument("bad rank interval");
            for(int t=g.l;t<=g.h;++t)rankGroup_[t]=k;
        }
        for(int i=0;i<n_;++i)for(int j=i+1;j<n_;++j){
            I64 a=jobs[i].o*jobs[j].p,b=jobs[j].o*jobs[i].p;
            base_[i]+=std::min(a,b);
            out_[i]+=std::max<I64>(0,a-b);out_[j]+=std::max<I64>(0,b-a);
            in_[i]+=std::max<I64>(0,b-a);in_[j]+=std::max<I64>(0,a-b);
        }
        values_.assign(N*g_,0);
        std::vector<Event> intersections,queries;intersections.reserve(N);queries.reserve(N);
        for(int i=0;i<n_;++i)for(int j=i+1;j<n_;++j){
            // ℓ_i = ℓ_j at r=(o_i-o_j)/(p_i-p_j); r=0 is already
            // handled by initial right-limit order.
            I64 a=jobs[i].o-jobs[j].o,b=jobs[i].p-jobs[j].p;
            if(b<0)a=-a,b=-b;
            if(a>0&&b>0)intersections.push_back({{a,b},i,j});
            queries.push_back({{jobs[i].o+jobs[j].o,jobs[i].p+jobs[j].p},i,j});
        }
        std::sort(intersections.begin(),intersections.end(),byR);
        std::sort(queries.begin(),queries.end(),byR);
        std::vector<int> order(n_),pos(n_);
        std::iota(order.begin(),order.end(),0);
        auto rightOrder=[&](int i,int j){
            if(jobs[i].p!=jobs[j].p)return jobs[i].p>jobs[j].p;
            return i<j;
        };
        std::sort(order.begin(),order.end(),[&](int i,int j){
            return jobs[i].o!=jobs[j].o?jobs[i].o<jobs[j].o:rightOrder(i,j);
        });
        Fenwick fw(n_);
        for(int t=0;t<n_;++t){int i=order[t];pos[i]=t;fw.inc(t,jobs[i].o,jobs[i].p);}
        auto put=[&](int t,int i){
            int old=order[t];
            if(old!=i){fw.inc(t,jobs[i].o-jobs[old].o,jobs[i].p-jobs[old].p);order[t]=i;}
            pos[i]=t;
        };
        size_t ie=0;
        // Equal-r groups are processed as connected components of the
        // line-crossing graph, with group membership restricted to lines
        // sharing the same value at the event. Unrelated simultaneous
        // crossings are never mixed. Repeated identical lines intersect
        // any nonparallel crossing line at the same event and thus join
        // the same component.
        std::vector<int> parent(n_,-1),sz(n_),active;
        auto root=[&](int i){while(parent[i]!=i)i=parent[i];return i;};
        auto ensure=[&](int i){if(parent[i]<0){parent[i]=i;sz[i]=1;active.push_back(i);}};
        std::vector<std::vector<int>> comp(n_);
        std::vector<int> slots;
        auto applyCrossings=[&](){
            size_t ee=ie+1;
            while(ee<intersections.size()&&intersections[ee].x==intersections[ie].x)++ee;
            if(ee==ie+1){
                int i=intersections[ie].i,j=intersections[ie].j;
                int a=pos[i],b=pos[j];
                // Distinct crossing lines are adjacent unless a third
                // line intersects at the same rational event.
                assert(std::abs(a-b)==1);
                put(a,j);put(b,i);
            }else{
                active.clear();
                for(size_t k=ie;k<ee;++k){
                    int i=intersections[k].i,j=intersections[k].j;ensure(i);ensure(j);
                    i=root(i);j=root(j);if(i==j)continue;
                    if(sz[i]<sz[j])std::swap(i,j);
                    parent[j]=i;sz[i]+=sz[j];
                }
                for(int i:active)comp[root(i)].push_back(i);
                for(int i:active)if(parent[i]==i){
                    auto& c=comp[i];slots.clear();
                    for(int j:c)slots.push_back(pos[j]);
                    std::sort(slots.begin(),slots.end());
                    assert(slots.back()-slots.front()+1==int(slots.size()));
                    std::sort(c.begin(),c.end(),rightOrder);
                    for(size_t k=0;k<c.size();++k)put(slots[k],c[k]);
                    c.clear();
                }
                for(int i:active)parent[i]=-1;
            }
            ie=ee;
        };
        for(const Event& q:queries){
            while(ie<intersections.size()&&!(q.x<intersections[ie].x))applyCrossings();
            const int i=q.i,j=q.j,pi=pos[i],pj=pos[j];
            const I64 O=q.x.a,P=q.x.b;
            auto delta=[&](int x){return P*jobs[x].o-O*jobs[x].p;};
            // Number of negative slopes in the order, excluding both arc endpoints.
            int l=0,r=n_;
            while(l<r){int mid=(l+r)/2;if(delta(order[mid])<0)l=mid+1;else r=mid;}
            int bottom=l-(pi<l)-(pj<l);
            size_t id=size_t(index(i,j))*g_;
            for(int mode=0;mode<g_;++mode){
                const int t=std::clamp(bottom,groups[mode].l,groups[mode].h);
                int len=t;
                // Count prefix length containing t nonendpoint lines.
                while(len-(pi<len)-(pj<len)<t)++len;
                auto sum=fw.prefix(len);
                if(pi<len)sum.o-=jobs[i].o,sum.p-=jobs[i].p;
                if(pj<len)sum.o-=jobs[j].o,sum.p-=jobs[j].p;
                values_[id+mode]=out_[i]+out_[j]+P*sum.o-O*sum.p;
                assert(values_[id+mode]+d(i,j)>=0&&values_[id+mode]-d(i,j)>=0);
            }
        }
        return true;
    }
};
}
