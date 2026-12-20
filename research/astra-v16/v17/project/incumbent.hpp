namespace warm_single {
using S=vector<int>;
using Z=astra_pareto::I;
struct Candidate{S p; routing::Sol v;Z lo=-1,hi=-1;};
Candidate champion;
bool take(const S&p,bool proof=false){
 auto v=routing::eval(p);
 if(v.bill>routing::capB)return false;
 auto e=astra_pareto::exp_interval(v.bill,v.arcs.risk,routing::capB);
 long long x=routing::Q+v.arcs.gain;
 Candidate w{p,v,Z(x)*e.lo,Z(x)*e.hi};
 if(champion.lo<0||w.lo>champion.hi||(proof&&w.hi>=champion.lo)){champion=move(w);return true;}
 return false;
}
}
