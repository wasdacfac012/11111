#include "io.hpp"
#include "coalition.hpp"
int main(int argc,char**argv){
 using namespace routing;AstraTextReader f;if(!f.load())return 2;
 vector<Seq> pool;
 ifstream in(argv[1]);Seq p(n);
 while(in>>p[0]){
  for(int i=1;i<n;i++)in>>p[i];
  for(auto&x:p)--x;
  if(eval(p).bill<=capB&&find(pool.begin(),pool.end(),p)==pool.end())pool.push_back(p);
 }
 if(pool.empty())return 3;
 auto r=make_unique<coalition::Engine>();double before=-1e99;
 for(auto&q:pool)before=max(before,r->value(q));
 auto t=sec();p=r->search(pool,t+atof(argv[2]),atoi(argv[3]));
 for(int x:p)cout<<x+1<<" ";cout<<"\n";
 cerr<<setprecision(12)<<pool.size()<<" "<<r->rounds<<" "<<r->peak<<" "<<r->expanded<<" "<<r->steps<<" "<<(exp(r->best)-exp(before))*100/(Q+100000.*(n-1))<<" "<<sec()-t<<"\n";
}
