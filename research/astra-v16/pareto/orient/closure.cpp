#include "closure.hpp"
using namespace orientation;
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 auto q=make_unique<Quote>();q->setup(argc==1||atoi(argv[1])!=0);
 double t=sec();q->directions();double prep=sec();
 cerr<<"smith="<<q->smith/2<<" lb2="<<q->base<<" gain2="<<q->gain<<" nodes="<<q->nodes<<" links="<<q->links<<" active="<<q->active<<" cut="<<t<<" prep="<<prep;
 int fixed=0,free=0;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(q->id[i][j])++free,fixed+=q->base+q->forced[i][j]>2*capB;
 cerr<<" free="<<free<<" fixed="<<fixed;
 Seq ans;L best=INF;
 for(int mode=0;mode<3;mode++){
    auto p=q->construct(mode);auto v=eval(p);
    cerr<<" g"<<mode<<"="<<v.bill;
    if(v.bill<best)ans=p,best=v.bill;
 }
 cerr<<" best="<<best<<" excess="<<2*best-q->base<<" sec="<<sec()<<"\n";
 if(ans.empty()||best>capB)return 3;
 for(int i:ans)cout<<i+1<<" ";cout<<"\n";
}
