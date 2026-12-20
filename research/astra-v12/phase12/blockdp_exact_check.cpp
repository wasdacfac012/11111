// Test program only: exact region graph with singleton blocks.
#define main astra_blockdp_program_main
#include "AstraBlockDP.cpp"
#undef main
int main(int argc, char**argv){
 using namespace astra_blockdp;
 deadline=4.;
 if(!astra_blockdp::read()||argc!=2)return 2;
 vector<int>p;int i;ifstream f(argv[1]);while(f>>i)p.push_back(i-1);
 if(!retain(p))return 3;
 vector<int>cuts(n+1);iota(cuts.begin(),cuts.end(),0);
 Region d(p,cuts);
 if(!d.ready)return 4;
 exactDP(p,d);
 if(completeExact!=1)return 5;
 for(int t=0;t<n;t++)cout<<best[t]+1<<(t+1==n?'\n':' ');
 return 0;
}
