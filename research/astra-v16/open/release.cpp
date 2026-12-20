#define NO_MAIN
#include "profilechain.cpp"
#include "release.hpp"
using namespace release16;
double points(Sol a){
 if(a.bill>capB)return 0;
 return 100.*(Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.bill*invB-2e-6*a.arcs.risk);
}
template<int D>void run(const vector<Seq>&c,const Seq&ref,Seq&best,mt19937&rng,int count){
 vector<unsigned> masks;
 for(unsigned q=1;q<1u<<c.size();q++)if(__builtin_popcount(q)==D-1)masks.push_back(q);
 shuffle(masks.begin(),masks.end(),rng);
 Subspace<D> box;
 int H=Q+eval(ref).arcs.gain;
 vector<pair<long long,unsigned>> v;
 for(int i=0;i<min(60,int(masks.size()));i++){
    unsigned q=masks[i];
    box.init(c,ref,q);
    v.push_back({box.volume,q});
 }
 sort(v.begin(),v.end());
 cerr<<"dim="<<D<<" count="<<v.size()<<" volume min="<<v[0].first<<" median="<<v[v.size()/2].first<<" top="<<v.back().first<<'\n';
 for(int i=0;i<min(count,int(v.size()));i++){
    unsigned q=v[i].second;
    double t=sec();box.init(c,ref,q);
    auto p=box.solve(H);auto z=eval(p);double y=points(z);
    if(y>points(eval(best)))best=p;
    cerr<<D<<' '<<q<<' '<<box.volume<<' '<<box.maxBox<<' '<<box.reachable<<' '<<box.arrivals<<' '<<setprecision(13)<<points(eval(ref))<<' '<<y<<' '<<y-points(eval(ref))<<' '<<sec()-t<<'\n';
 }
}
int main(int argc,char**argv){
 AstraTextReader t;if(!t.load())return 1;
 auto c=decompose();Seq p(n);ifstream f(argv[1]);for(int&x:p)f>>x,--x;
 if(eval(p).bill>capB||c.size()<5||c.size()>16)return 2;
 Seq best=p;mt19937 rng(128591);
 run<4>(c,p,best,rng,6);run<5>(c,p,best,rng,1);
 for(int x:best)cout<<x+1<<' ';cout<<'\n';
}
