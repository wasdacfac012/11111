#pragma once
#include <algorithm>
#include <cmath>
#include <optional>
namespace online_allocation {
// One tracker per resumable stage. Only accepted improvements to a full,
// globally feasible incumbent count. The first point (0,0) is implicit.
struct Tracker {
    double t=0, tau=0, earned=0;
    double mx=0, my=0, xx=0, xy=0;
    int count=1;
    void add(double wall, double before, double after) {
        if(!(wall>0) || !std::isfinite(wall) || !std::isfinite(before) ||
           !std::isfinite(after))return;
        if(tau==0)tau=wall;
        t+=wall;earned+=std::max(0.,after-before);
        const double x=std::log1p(t/tau),dx=x-mx;
        ++count;mx+=dx/count;my+=(earned-my)/count;
        xx+=dx*(x-mx);xy+=dx*(earned-my);
    }
    double slope() const{return xx>0?std::max(0.,xy/xx):0.;}
};
// 'remaining' excludes mandatory finalization and safety overhead.
// nullopt means keep the previous scheduler. 'next' is the estimated wall
// time of the next indivisible A batch. Reconsider after each full batch.
inline std::optional<double> target(const Tracker& a,const Tracker& b,
                                    double remaining,double next) {
    if(remaining<=0||next>remaining)return 0.;
    if(!a.tau||!b.tau||!(next>0))return std::nullopt;
    const double u=a.slope(),v=b.slope();
    if(!(u+v>0))return std::nullopt;
    const double sa=a.t+a.tau,sb=b.t+b.tau;
    double x=std::clamp((u*(remaining+sb)-v*sa)/(u+v),0.,remaining);
    if(x>=next)return x;
    // Over [next,R] a concave objective with optimum below next is
    // nonincreasing. The only candidates are zero and one complete batch.
    double delta=u*std::log1p(next/sa)-v*std::log1p(next/(sb+remaining-next));
    return delta>0?next:0.;
}
}
