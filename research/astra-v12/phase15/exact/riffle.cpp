// Stable two-list partitions, charged by the exact set of inverted pairs.
#define main archive_joint_main
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace riffle {
using namespace routing;
using Mask=bitset<Max>;
int N,P[Max],l[Max],r[Max];
Load y[Max];Mask prec[Max];Link E[Max][Max];
Seq route,record;Sol base,best;
double mu,limit;int retain,algorithm=0;
long long nodes=0,finished=0,hits=0,trials=0,sweeps=0,open=0,pruned=0;
int maxShift=0,nchg=0,maxparts=0;
L scalar;
Z charge,cd;
Z bestkey;
bool reverseOrder;
struct Label{
    Mask B; // right-list tasks, indexed by rank
    Load rhs;
    Link diff;
    L bill;
    int slack,name,count;
};
struct Move{
    double key;int i;
};
double score(Sol z){return 100.*(Q+z.arcs.gain)/(Q+100000.*(n-1))*exp(-z.arcs.risk/500000.-z.bill*invB);}
long double logval(Sol z){
    return logl(Q+z.arcs.gain)-z.arcs.risk/500000.L-(long double)z.bill/capB;
}
int H;
inline Z flatvalue(Link a){return Z(a.gain)*500000-L(H)*a.risk;}
inline double quality(Link diff,L c){return (double(diff.gain)/H-diff.risk/500000.)-mu*double(c)*invB;}
void build(bool backward){
    reverseOrder=backward;
    base=best=eval(route);record=route;H=Q+base.arcs.gain;
    if(base.bill>capB||H<=0)throw runtime_error("need valid seed and positive Q+G");
    bestkey=0;
    for(int i=0;i<n;i++)P[i]=route[backward?n-1-i:i];
    P[n]=n;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)E[i][j]=backward?arc[P[j]][P[i]]:arc[P[i]][P[j]];
    for(int i=0;i<n;i++){
        int u=P[i];y[i]=job[u];
        if(backward)swap(y[i].fee,y[i].tok);
        l[i]=backward?n-1-Hi[u]:Lo[u];r[i]=backward?n-1-Lo[u]:Hi[u];
        prec[i].reset();
        for(int j=0;j<i;j++)if((backward?succs[u]:preds[u])[P[j]])prec[i].set(j);
    }
}
void finish(const Label&t,int v,int j){
    finished++;
    Link a=t.diff+E[j][v]+E[t.name][j+1]-E[j][j+1];
    L c=base.bill+t.bill;
    if(c>capB)return;
    Z point=flatvalue(a)*capB-Z(500000)*H*t.bill;
    if(point>bestkey)bestkey=point;
    if(point<=0)return;
    Sol z{c,base.arcs+a};
    if(logval(z)<=logval(best)+1e-18L)return;
    Seq proposal;
    for(int i=0;i<=j;i++)if(!t.B[i])proposal.push_back(P[i]);
    for(int i=v;i<=j;i++)if(t.B[i])proposal.push_back(P[i]);
    for(int i=j+1;i<n;i++)proposal.push_back(P[i]);
    if(reverseOrder)reverse(proposal.begin(),proposal.end());
    Sol z2=eval(proposal);
    if(z2.arcs.gain!=z.arcs.gain||z2.arcs.risk!=z.arcs.risk||z2.bill!=z.bill)throw runtime_error("bad delta");
    int blocks=1;
    for(int i=v+1;i<=j;i++)blocks+=t.B[i]!=t.B[i-1];
    maxparts=max(maxparts,blocks);
    maxShift=max(maxShift,j-v);
    best=z;record=proposal;hits++;
}
vector<Label> A,B,toA,toB;
vector<Move> w;
void pick(vector<Label>&s){
    if(retain==0||(int)s.size()<=retain)return;
    w.clear();int h=0;
    for(auto &t:s){
        double q=quality(t.diff,t.bill);
        w.push_back({-q,h++});
    }
    nth_element(w.begin(),w.begin()+retain,w.end(),[](Move a,Move b){return a.key<b.key||(a.key==b.key&&a.i<b.i);});
    vector<int> chosen;
    for(int j=0;j<retain;j++)chosen.push_back(w[j].i);
    sort(chosen.begin(),chosen.end());h=0;
    for(int i:chosen)s[h++]=s[i];
    pruned+=s.size()-retain;s.resize(retain);
}
inline bool allow(const Label&t,int j){
    return t.count<=j-l[j]&&t.slack>=1&&(t.B&prec[j]).none();
}
inline void addleft(Label&t,int j){
    t.bill+=flip(t.rhs,y[j]);t.slack--;
}
inline void addright(Label&t,int j){
    t.B.set(j);t.count++;t.rhs=t.rhs+y[j];t.slack=min(t.slack,r[j]-j);
}
bool process(bool backward){
    build(backward);
    for(int v=0;v<n-1;v++){
        if(sec()>limit)return false;
        trials++;
        int u=v?v-1:n;
        A.clear();B.clear();
        Label z{};z.diff=Link{}-E[u][v];z.name=u;z.slack=n;
        addright(z,v);B.push_back(z);
        for(int j=v+1;j<n;j++){
            toB.clear();toA.clear();nodes+=A.size()+B.size();
            int na=0,nb=0;
            for(auto&t:A){
                // Previous task at j-1 was taken on the left.
                if(t.slack&&r[j]>j){
                    Label p=t;
                    p.diff=p.diff+E[t.name][j]-E[j-1][j];p.name=j-1;addright(p,j);
                    toB.push_back(p);
                }
                if(allow(t,j)){
                    addleft(t,j);finish(t,v,j);
                    if(t.slack)A[na++]=t;
                }
            }
            for(auto&t:B){
                if(allow(t,j)){
                    Label p=t;
                    p.diff=p.diff+E[t.name][j]-E[j-1][j];p.name=j-1;addleft(p,j);
                    finish(p,v,j);
                    if(p.slack)toA.push_back(p);
                }
                if(t.slack&&r[j]>j){
                    addright(t,j);B[nb++]=t;
                }
            }
            A.resize(na);B.resize(nb);
            pick(toA);pick(toB);
            A.insert(A.end(),toA.begin(),toA.end());
            B.insert(B.end(),toB.begin(),toB.end());
            if(A.empty()&&B.empty())break;
            if(A.size()+B.size()>(1<<17))throw runtime_error("full frontier exceeds memory guard");
        }
    }
    return true;
}
int program(int argc,char**argv){
    AstraTextReader read;if(argc<2||!read.load()||!read.finish())return 2;
    ifstream f(argv[1]);route.resize(n);for(auto&i:route){if(!(f>>i)||i<1||i>n)return 2;--i;}
    retain=argc>2?stoi(argv[2]):1;
    limit=argc>3?stod(argv[3]):3.5;
    mu=argc>4?stod(argv[4]):1;
    int rounds=argc>5?stoi(argv[5]):2;
    if(retain<0||rounds<1)return 2;
    auto initial=score(eval(route));int misses=0;
    for(int j=0;j<rounds&&misses<2;j++){
        bool full=process((j&1)^(argc>6&&stoi(argv[6])));
        if(full)sweeps++;
        if(route==record)misses++;else{misses=0;route=record;nchg++;}
        if(!full){open++;break;}
    }
    for(int i=0;i<n;i++)cout<<route[i]+1<<(i+1==n?'\n':' ');
    rusage ru{};getrusage(RUSAGE_SELF,&ru);
    double now=score(eval(route));
    cerr<<setprecision(16)<<"{\"n\":"<<n<<",\"initial\":"<<initial<<",\"best\":"<<now<<",\"gain\":"<<now-initial<<",\"trials\":"<<trials<<",\"sweeps\":"<<sweeps<<",\"pruned\":"<<pruned<<",\"nodes\":"<<nodes<<",\"leaves\":"<<finished<<",\"hits\":"<<hits<<",\"open\":"<<open<<",\"maxshift\":"<<maxShift<<",\"nchg\":"<<nchg<<",\"maxparts\":"<<maxparts<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<"}\n";
    return 0;
}
}
int main(int n,char**v){try{return riffle::program(n,v);}catch(exception&e){cerr<<e.what()<<"\n";return 2;}}
