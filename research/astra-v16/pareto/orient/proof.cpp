#include "proof.hpp"
using namespace orientation;
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 auto z=make_unique<Proof>();
 z->run(argc<2||atoi(argv[1]),argc<3?2:atoi(argv[2]));
 cerr<<" nodes="<<z->visits<<" pruned="<<z->pruned<<" dominated="<<z->dominated
 <<" best="<<z->best<<" budget="<<capB<<" proof="<<z->complete<<" sec="<<sec()<<"\n";
 if(z->answer.empty()||z->best>capB)return 3;
 for(int i:z->answer)cout<<i+1<<' ';cout<<'\n';
}
