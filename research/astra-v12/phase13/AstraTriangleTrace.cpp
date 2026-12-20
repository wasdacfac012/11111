// Independent development diagnostic: compare exact priced and unpriced conditional factors.
// The witness is provided by the historical development set, not used to set prices.
#define ASTRA_TRIANGLE_NO_MAIN
#include "AstraTriangle.cpp"
int main(int argc,char**argv){
 using namespace tri13;
 try{
  if(argc!=2)throw runtime_error("usage: input <instance>; arg witness");
  auto g=Instance::load();vector<int>p(g.n);ifstream w(argv[1]);for(int &i:p){if(!(w>>i))throw runtime_error("witness parse");--i;}
  if(!g.legal(p)||g.bill(p)>g.cap)throw runtime_error("bad witness");
  Engine e(g);auto raw=e.trace(p);
  e.run(100,2,.45,true);e.verify_route(p);
  auto price=e.trace(p);
  int stronger=0,weaker=0,equal=0;I maxdelta=0,mindelta=0;long double mean=0,meanmax=0;
  for(int t=0;t<g.n;t++){
    I d=price[t]-raw[t];stronger+=d>0;weaker+=d<0;equal+=d==0;maxdelta=max(maxdelta,d);mindelta=min(mindelta,d);
    mean+=(long double)d/g.cap;meanmax+=(long double)max(0LL,d)/g.cap;
  }
  cout<<g.n<<","<<e.k<<","<<e.cut_added<<","<<g.cap<<","<<g.bill(p)<<","<<raw[0]<<","<<price[0]<<","<<stronger<<","<<weaker<<","<<equal<<","<<maxdelta<<","<<mindelta<<","<<setprecision(14)<<mean/g.n<<","<<meanmax/g.n<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
