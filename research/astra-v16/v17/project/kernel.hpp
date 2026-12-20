namespace kernel {
using ::routing::I64;
using ::routing::Seq;
using ::routing::Max;
using ::routing::INF;
using ::routing::Clock;
using ::routing::Link;
using ::routing::Load;
using ::routing::flip;
using ::routing::n;
using ::routing::Q;
using ::routing::Lo;
using ::routing::Hi;
using ::routing::edges;
using ::routing::capB;
using ::routing::fixedBill;
using ::routing::invB;
using ::routing::arc;
using ::routing::job;
using ::routing::pre;
using ::routing::post;
using ::routing::topo;
using ::routing::preds;
using ::routing::succs;
using ::routing::flat;
using ::routing::freeRun;
using ::routing::Sol;
using ::routing::eval;
constexpr double rho=2.e-6;
inline auto start=Clock::now();
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
inline double limit=4.12;
inline uint64_t state=20261208;
inline unsigned rng(){
 state^=state>>12;state^=state<<25;state^=state>>27;
 return (state*2685821657736338717ULL)>>32;
}
inline int rnd(int k){return (uint64_t(rng())*k)>>32;}
inline double roll(){return (rng()+.5)/4294967296.;}
inline Sol bestSol,cheap;
inline Seq ans,backup;
inline void keep(const Seq&p){
 Sol a=eval(p);
 if(a.bill<cheap.bill){cheap=a;backup=p;}
 if(a.beats(bestSol)){bestSol=a;ans=p;}
}
inline bool valid(){return bestSol.bill<=capB && int(ans.size())==n;}
inline bool writeBest(){
 if(!valid())return false;
 auto check=eval(ans);
 if(check.bill!=bestSol.bill||check.arcs.gain!=bestSol.arcs.gain||check.arcs.risk!=bestSol.arcs.risk)return false;

 return true;
}

inline void reset(double budget,uint64_t seed){
 start=Clock::now();limit=budget;state=seed;bestSol={};cheap={};ans.clear();backup.clear();
}
}
