// Every engine sees a common monotone wall clock. Only complete legal solutions
// can reset the observed waiting time. Never interrupt a feasibility repair.
namespace control {
struct Pacer {
 double begin=0,end=0,last=0,period=.22,next=0,record=-1e200;
 int passes=0,stale=0,wins=0;
 bool switched=false;
 void start(double deadline) {
    *this={};begin=last=::routing::sec();next=begin+.05;end=deadline;
 }
 bool observe(bool valid,double utility,bool batch=true) {
    const double now=::routing::sec();
    if(!valid || (!batch&&now<next))return false;
    next=now+.05;++passes;
    if(utility>record+1e-9){
       if(wins)period=.7*period+.3*(now-last);
       ++wins;record=utility;last=now;stale=0;
       return false;
    }
    ++stale;
    const double idle=clamp(4.*period,.74,1.38);
    if(now<begin+.60*(end-begin)||now-last<idle||stale<2||end-now<.14)return false;
    switched=true;return true;
 }
 bool completed(){
    return observe(::kernel::valid(),::kernel::bestSol.util());
 }
};
inline Pacer pace;
}
