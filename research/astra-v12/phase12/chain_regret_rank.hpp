#pragma once
#include "chain_regret_arc.hpp"
// Lower convex-envelope resource allocation for chain-pair regret.
namespace chainpair {
using Wide=__int128_t;
struct RegretRankHull {
    struct Point{int q;I64 f;};
    struct Segment{int len;I64 rise;};
    vector<Segment> segments;
    int low=0,high=0,bottom=0;
    I64 base=0;
    bool possible=true;
    static bool lessSlope(const Segment&a,const Segment&b){
        return Wide(a.rise)*b.len<Wide(b.rise)*a.len;
    }
    // Add one independent variable with finite integer values. Convex hull
    // allows fractional counts and bridges holes in the original table:
    // every original integer-feasible point remains a valid upper witness
    // for the minimizing relaxation.
    template<class F> void add(int l,int h,F value){
        vector<Point> p;
        for(int q=l;q<=h;q++){
            I64 f=value(q);if(f>=routing::INF)continue;
            Point x{q,f};
            while(p.size()>=2){
                auto a=p[p.size()-2],b=p.back();
                if(Wide(b.f-a.f)*(x.q-b.q)>=Wide(x.f-b.f)*(b.q-a.q))p.pop_back();
                else break;
            }
            p.push_back(x);
        }
        if(p.empty()){possible=false;return;}
        low+=p.front().q;high+=p.back().q;base+=p.front().f;
        for(int i=1;i<(int)p.size();i++)segments.push_back({p[i].q-p[i-1].q,p[i].f-p[i-1].f});
    }
    void addFixed(int q,I64 f){
        if(f>=routing::INF){possible=false;return;}
        low+=q;high+=q;base+=f;
    }
    void finish(){
        sort(segments.begin(),segments.end(),lessSlope);
        bottom=low;
        for(auto e:segments)if(e.rise<0)bottom+=e.len;
    }
    // floor of the continuous convex resource allocation at integer q.
    // Multiplications use signed int128 to ensure outward rounding.
    I64 at(int q)const{
        if(!possible||q<low||q>high)return routing::INF;
        int rem=q-low;I64 res=base;
        for(auto e:segments){
            if(rem>=e.len){res+=e.rise;rem-=e.len;}
            else if(rem>0){
                Wide z=Wide(e.rise)*rem;
                res+=I64(z/e.len-(z%e.len<0));rem=0;break;
            }else break;
        }
        return max<I64>(0,res);
    }
    I64 interval(int l,int h)const{
        l=max(l,low);h=min(h,high);
        if(!possible||l>h)return routing::INF;
        return at(clamp(bottom,l,h));
    }
};
struct RegretRankModel {
    const RegretArcModel *a;
    explicit RegretRankModel(const RegretArcModel&A):a(&A){}
    RegretRankHull slot(int i,const vector<int>*prefix=nullptr)const{
        RegretRankHull h;auto&m=*a->m;int k=m.chains.size(),lane=m.lane[i];
        if(prefix&&(*prefix)[lane]>m.offset[i]){h.possible=false;return h;}
        h.addFixed(m.offset[i],0);
        for(int b=0;b<k;b++)if(b!=lane){
            auto&r=a->regret[i][b];
            h.add(prefix?(*prefix)[b]:0,(int)r.size()-1,[&](int q){return r[q];});
        }
        h.finish();return h;
    }
    RegretRankHull arc(int i,int j,const vector<int>*prefix=nullptr)const{
        RegretRankHull h;auto&m=*a->m;int k=m.chains.size();
        if(a->cost(i,j)>=routing::INF){h.possible=false;return h;}
        if(i==n){
            if(prefix&&any_of(prefix->begin(),prefix->end(),[](int q){return q>0;})){
                h.possible=false;return h;
            }
            h.addFixed(-1,a->cost(i,j));h.finish();return h;
        }
        if(prefix&&(*prefix)[m.lane[i]]>m.offset[i]){h.possible=false;return h;}
        if(j==n){h.addFixed(n-1,a->cost(i,j));h.finish();return h;}
        int lane=m.lane[i],other=m.lane[j];
        if(prefix&&(*prefix)[other]>m.offset[j]){h.possible=false;return h;}
        h.addFixed(m.offset[i],0);
        if(lane!=other){
            I64 x=a->regret[i][other][m.offset[j]],y=a->regret[j][lane][m.offset[i]+1];
            if(x>=routing::INF||y>=routing::INF){h.possible=false;return h;}
            h.addFixed(m.offset[j],x+y);
        }
        for(int b=0;b<k;b++)if(b!=lane&&b!=other){
            auto&x=a->regret[i][b];auto&y=a->regret[j][b];
            h.add(prefix?(*prefix)[b]:0,(int)x.size()-1,[&](int q){
                if(x[q]>=routing::INF||y[q]>=routing::INF)return routing::INF;
                return x[q]+y[q];
            });
        }
        h.finish();return h;
    }
};
}
