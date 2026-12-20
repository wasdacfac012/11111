#include "io.hpp"
#include "splice.hpp"
int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader f;if(!f.load())return 2;
 Seq p(n);ifstream in(argv[1]);for(auto&x:p){in>>x;--x;}if(eval(p).bill>capB)return 3;
 auto s=make_unique<splice16::Solver>();
 s->init(p,15076213,argc>5?atof(argv[5]):1.);
 double a=s->score;
 p=s->run(sec()+atof(argv[2]),atoi(argv[3]),argc>4&&atoi(argv[4]));
 for(int x:p)cout<<x+1<<" ";cout<<"\n";
 double den=(Q+100000.*(n-1));
 cerr<<setprecision(12)<<s->count<<" "<<s->wins<<" "<<s->states<<" "<<s->links<<" "<<s->dead<<" "<<(exp(s->score)-exp(a))*100/den<<" "<<sec()<<"\n";
}
