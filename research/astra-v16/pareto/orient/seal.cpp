#include "seal.hpp"
using namespace orientation;
int main(){
 AstraTextReader f;if(!f.load()||!f.finish())return 2;
 auto p=make_unique<Seal>();p->execute();
 cerr<<"updates="<<p->extra<<" passes="<<p->passes<<" moved="<<p->lifts<<" conditional2="<<p->q.base
     <<" nodes="<<p->visits<<" pruned="<<p->pruned<<" dominated="<<p->dominated
     <<" best="<<p->best<<" budget="<<capB<<" proof="<<p->complete<<" sec="<<sec()<<"\n";
 if(p->answer.empty()||p->best>capB)return 3;
 for(int x:p->answer)cout<<x+1<<" ";cout<<"\n";
}
