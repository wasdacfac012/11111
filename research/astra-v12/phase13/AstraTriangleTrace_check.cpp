#define ASTRA_TRIANGLE_NO_MAIN
#include "AstraTriangle.cpp"
int main(int argc,char**argv){
 using namespace tri13;
 try{
   if(argc>1&&string(argv[1])=="--selftest"){
    int count=argc>2?stoi(argv[2]):400;rng.seed(1391);long long cases=0,cuts=0,routes=0,prefixes=0,strong=0,weak=0;
    for(int r=0;r<count;r++){
      auto g=gen(3+rng()%6,1+r%2);auto x=exact_global(g);Engine U(g),E(g,false,x.opt);E.run(100,3,1.,true);
      if(E.cut.empty())continue;++cases;cuts+=E.cut_added;
      vector<int>p(g.n);iota(p.begin(),p.end(),0);
      do{if(g.legal(p)){auto a=U.trace(p),b=E.trace(p);++routes;prefixes+=g.n+1;for(int t=0;t<=g.n;t++){strong+=b[t]>a[t];weak+=b[t]<a[t];}}}while(next_permutation(p.begin(),p.end()));
    }
    cout<<"generated,cases_with_cuts,cuts,legal_routes,checked_prefixes,stronger,weaker\n"<<count<<","<<cases<<","<<cuts<<","<<routes<<","<<prefixes<<","<<strong<<","<<weak<<"\n";
    return 0;
   }
   auto g=Instance::load();if(g.n>9)throw runtime_error("n too large");
   auto x=exact_global(g);Engine U(g),E(g,false,x.opt);E.run(100,3,.5,true);
   long long routes=0,prefixes=0,strong=0,weak=0;
   if(!E.cut.empty()){
    vector<int>p(g.n);iota(p.begin(),p.end(),0);
    do{if(g.legal(p)){auto a=U.trace(p),b=E.trace(p);++routes;prefixes+=g.n+1;for(int t=0;t<=g.n;t++){strong+=b[t]>a[t];weak+=b[t]<a[t];}}}while(next_permutation(p.begin(),p.end()));
    if(routes!=x.count)throw runtime_error("count mismatch");
   }
   cout<<g.n<<","<<E.cut_added<<","<<routes<<","<<prefixes<<","<<strong<<","<<weak<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
