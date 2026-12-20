#define main astra_blockdp_program_main
#include "AstraBlockDP.cpp"
#undef main
int main(int argc,char**argv){
 using namespace astra_blockdp;
 if(argc!=3||!astra_blockdp::read())return 2;
 B=1000000000000000LL;deadline=4.;
 vector<int>orig;int x;ifstream f(argv[1]);while(f>>x)orig.push_back(x-1);
 if(!retain(orig))return 3;
 Val saved=bestVal;double savedScore=bestScore;
 int q=max(1,Q+bestVal.g);
 vector<int>selected;vector<pair<int,int>>ranges;
 bool full=atoi(argv[2]);
 for(int t=0;t<n;t++)if(full||t%2==0||t==n-1){selected.push_back(orig[t]);ranges.push_back({t,t+1});}
 insertionDP(orig,ranges,1.);
 double a=insertionLinearBest;bool fa=insertionFinished;
 best=orig;bestVal=saved;bestScore=savedScore;
 sparseInsertion(orig,selected,1.);
 double b=sparseLinearBest;bool fb=sparseFinished;
 cout<<setprecision(17)<<q<<" "<<a<<" "<<b<<" "<<fa<<" "<<fb<<'\n';
 return (!fa||!fb)?4:0;
}
