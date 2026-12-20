// Post-hoc necessary edit-distance certificate. No solver is tuned or run.
#include "../../global/reader.hpp"
#include "../../global/integer_bound.hpp"
using namespace routing;
using namespace certificate;
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish()||argc<3||n<2)return 2;
 auto read=[&](int a){
    ifstream f(argv[a]);Seq p(n);for(int&x:p){if(!(f>>x))throw runtime_error("missing task");--x;}
    if(eval(p).bill>capB)throw runtime_error("infeasible route");return p;
 };
 auto ref=read(1);auto sol=eval(ref);int H=Q+sol.arcs.gain;assert(H>0);
 auto base=make_unique<Run>();base->estimate();
 auto edge=make_unique<A>();
 L cost[Max][Max];
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
    L c=base->charge[i][j];auto e=arc[i][j];
    cost[i][j]=c==BIG?BIG:static_cast<L>(min<Z>(Z(1000000000000000LL),Z(H)*c*S/(4*capB)))+L(H)*e.risk*S/500000-L(e.gain)*S;
 }
 const L D=500000;
 Z den=Z(2)*capB*D;
 Z target=-den*S*sol.arcs.gain + Z(2)*capB*S*H*sol.arcs.risk
        +Z(D)*S*H*(Z(2)*(sol.bill-base->M)-base->slot.answer);
 auto successor=[](const Seq&p){Seq next(n+1);int i=n;for(int j:p)next[i]=j,i=j;next[i]=n;return next;};
 Seq nextRef=successor(ref);
 vector<Seq> lines;
 for(int z=2;z<argc;z++)lines.push_back(successor(read(z)));
 auto certify=[&](int lo,int hi){
    vector<bitset<Max>> support(n+1);
    for(int z=lo;z<hi;z++)for(int i=0;i<=n;i++)support[i].set(lines[z][i]);
    int observed=0;
    for(int i=0;i<=n;i++)observed+=!support[i][nextRef[i]];
    int lower=0;L penalty=0,optimum=0;
    for(int b=26;b<=34;b++){
       L a=1LL<<b;
       for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)
          edge->w[i][j]=cost[i][j]==BIG?BIG:cost[i][j]+(!support[i][j]?a:0);
       edge->solve(n+1);
       Z gap=den*edge->answer-target;
       if(gap<=0)continue;
       int k=(gap+a*den-1)/(a*den);
       if(k>lower)lower=k,penalty=a,optimum=edge->answer;
    }
    assert(lower<=observed);
    cout<<n<<","<<observed<<","<<lower<<","<<penalty<<","<<optimum<<","<<digits(target)<<","<<digits(den)<<"\n";
 };
 for(int z=0;z<int(lines.size());z++)certify(z,z+1);
 for(int z=2;z<=int(lines.size());z++)certify(0,z);
}
