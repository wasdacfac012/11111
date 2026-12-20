// Exact Smith cost interactions of simultaneous contractions. Unconstrained-window branch.
// No pre-stored path: pass '-' to start from the cheapest Smith order.
#define main archive_joint_main
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace collect{
using namespace routing;
struct Part {
    Load y{}; Seq path;
    int first()const{return path.front();}
    int last()const{return path.back();}
};
using Group=vector<Part>;
struct Choice {
    int a,b;
    L cost,gamma,weight,raw,stability;
};
L gap[Max][Max],bh[Max][Max],arcw[Max][Max],outs[Max],ins[Max];
int rank0[Max];
double prc,alpha;
int H;long long rounds,merges,checked,candidates,smaller,bigger,stages,accepted;
int mode;
constexpr int LAST=12;
Seq best;
Sol top;
double deadline;
mt19937 mt(51239);
long double ls(Sol z){
    if(z.bill>capB)return -1e99L;
    return logl(Q+z.arcs.gain)-z.arcs.risk/500000.L-(long double)z.bill/capB;
}
long double score(Sol z){
    if(z.bill>capB)return 0;
    return 100.L*(Q+z.arcs.gain)/(Q+100000.L*(n-1))*expl(-z.arcs.risk/500000.L-(long double)z.bill/capB);
}
void offer(const Group&g,const Seq&ids){
    Seq p;
    for(int j:ids)p.insert(p.end(),g[j].path.begin(),g[j].path.end());
    auto z=eval(p);candidates++;
    if(z.bill<=capB&&ls(z)>ls(top)+1e-18L){top=z;best=move(p);accepted++;}
}
inline L c(Load a,Load b){return min(a.tok*b.fee,b.tok*a.fee);}
inline bool first(Load a,Load b){return a.tok*b.fee<b.tok*a.fee;}
Seq bySmith(const Group&g){
    Seq ids(g.size());iota(ids.begin(),ids.end(),0);
    sort(ids.begin(),ids.end(),[&](int a,int b){return first(g[a].y,g[b].y);});
    return ids;
}
L price(const Group&g){
    auto ids=bySmith(g);
    Seq p;
    for(int i:ids)p.insert(p.end(),g[i].path.begin(),g[i].path.end());
    return eval(p).bill;
}
Group parts(const Seq&p,const Seq&cuts){
    Group g(cuts.size()-1);
    for(int a=0;a+1<(int)cuts.size();a++)for(int i=cuts[a];i<cuts[a+1];i++){
        int x=p[i];g[a].y=g[a].y+job[x];g[a].path.push_back(x);
    }
    return g;
}
L interaction(const Group&g,const Choice&a,const Choice&b){
    auto p=g[a.a].y,q=g[a.b].y,u=g[b.a].y,v=g[b.b].y;
    return c(p+q,u+v)+c(p,u)+c(p,v)+c(q,u)+c(q,v)-c(p+q,u)-c(p+q,v)-c(p,u+v)-c(q,u+v);
}
void grid(const Group&g){
    auto ids=bySmith(g);int m=g.size();
    Load sum[Max]{};
    L off[Max]{};
    for(int h=0;h<m;h++){
        int i=ids[h];rank0[i]=h;
        sum[h+1]=sum[h]+g[i].y;
    }
    for(int h=0;h<m;h++){
        int i=ids[h];auto x=g[i].y;
        off[i]=sum[h].tok*x.fee+x.tok*(sum[m].fee-sum[h+1].fee);
    }
    for(int h=0;h<m;h++)for(int k=h+1;k<m;k++){
        int i=ids[h],j=ids[k];
        Load a=g[i].y,b=g[j].y,x=a+b;
        int lo=h+1,hi=k;
        while(lo<hi){int u=(lo+hi)/2;if(first(g[ids[u]].y,x))lo=u+1;else hi=u;}
        L ext=(sum[lo].tok-a.tok)*x.fee+(sum[m].fee-sum[lo].fee-b.fee)*x.tok;
        L extra=ext-off[i]-off[j]+c(a,b);
        gap[i][j]=extra+a.tok*b.fee;gap[j][i]=extra+b.tok*a.fee;
        if(gap[i][j]<0||gap[j][i]<0)throw logic_error("negative gap");
    }
}
void finish(const Group&g){
    int m=g.size();if(m>LAST)throw logic_error("tail");
    Seq by=bySmith(g);offer(g,by);
    using A=array<double,LAST>;using P=array<unsigned char,LAST>;
    vector<A> v(1<<m);vector<P> prev(1<<m);
    vector<L> os(1<<m);
    for(int s=1;s<(1<<m);s++){
        int low=__builtin_ctz(s);os[s]=os[s&(s-1)]+g[low].y.tok;
        if(!(s&(s-1)))continue;
        for(int t=s;t;t=t&(t-1)){
            int j=__builtin_ctz(t),p=s^(1<<j);
            double maxx=-1e100;int a=-1;
            for(int w=p;w;w=w&(w-1)){
                int i=__builtin_ctz(w);
                double x=v[p][i]+arcw[g[i].last()][g[j].first()];
                if(x>maxx){maxx=x;a=i;}
            }
            v[s][j]=maxx-os[p]*g[j].y.fee*prc;prev[s][j]=a;
        }
    }
    for(int j=0;j<m;j++){
        int u=j;Seq ids;
        for(int mask=(1<<m)-1;mask;){
            ids.push_back(u);
            int old=mask;mask^=1<<u;u=prev[old][u];
        }
        reverse(ids.begin(),ids.end());offer(g,ids);
    }
}
L contraction(Group&g,L budget){
    int m=g.size();stages++;
    grid(g);Match ap(m+1);
    ap.w[m][m]=-inf;
    for(int i=0;i<m;i++){
        ap.w[i][m]=ap.w[m][i]=0;
        for(int j=0;j<m;j++)if(i!=j){
            L rew=arcw[g[i].last()][g[j].first()];
            double y=rew-alpha*prc*gap[i][j];
            if(y < -3.9e13)y=-3.9e13;
            ap.w[i][j]=llround(y);
        }
        outs[i]=ins[i]=inf;
    }
    ap.solve();
    for(int i=0;i<=m;i++)for(int j=0;j<=m;j++)if(i!=j&&ap.mate[i]!=j){
        L z=-ap.w[i][j]-ap.u[i]-ap.v[j];
        outs[i]=min(outs[i],z);ins[j]=min(ins[j],z);
    }
    vector<Choice>w;
    for(int i=0;i<m;i++)if(ap.mate[i]!=m){
        int j=ap.mate[i];
        L stability=max(outs[i],ins[j]);
        L raw=arcw[g[i].last()][g[j].first()];
        w.push_back({i,j,gap[i][j],0,ap.w[i][j],raw,stability});
    }
    vector<Choice>chosen;
    bitset<Max>used;
    int want=max(1,min(m-LAST,m/4));L delta=0;
    for(int t=0;t<want;t++){
        int h=-1;double bv=-1e110;
        for(int j=0;j<(int)w.size();j++){
            auto&e=w[j];
            if(used[e.a]||used[e.b]||delta+e.cost+e.gamma>budget)continue;
            double val=e.raw-(e.cost+e.gamma)*prc+e.stability;
            if(mode==1)val+=e.stability*3;
            if(mode==2)val=double(e.stability)-prc*e.gamma;
            if(mode==3)val-=prc*(e.cost+e.gamma);
            if(val>bv){bv=val;h=j;}
        }
        if(h<0)break;
        Choice e=w[h];used.set(e.a);used.set(e.b);
        if(e.cost+e.gamma<0)throw logic_error("bad conditional cost");
        delta+=e.cost+e.gamma;
        chosen.push_back(e);
        for(auto&r:w)if(!used[r.a]&&!used[r.b]){
            L z=interaction(g,e,r);
            if(z<0)smaller++;if(z>0)bigger++;
            r.gamma+=z;
        }
    }
    if(chosen.empty())return -1;
    Group out;
    for(auto&e:chosen){
        Part p=g[e.a];auto&r=g[e.b];p.y=p.y+r.y;
        p.path.insert(p.path.end(),r.path.begin(),r.path.end());out.push_back(p);
    }
    for(int i=0;i<m;i++)if(!used[i])out.push_back(g[i]);
    if(price(out)-price(g)!=delta)throw logic_error("batch bill mismatch");
    checked++;merges+=chosen.size();g.swap(out);return delta;
}
void solve(Group g){
    L budget=capB-price(g);
    if(budget<0)return;
    while(g.size()>LAST){
        L add=contraction(g,budget);
        if(add<0||sec()>deadline){offer(g,bySmith(g));return;}
        budget-=add;
    }
    finish(g);
}
void setup(int hh){
    H=hh;prc=1e10/capB;
    if(H<1)H=1;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)arcw[i][j]=llround(1e10*arc[i][j].gain/H)-20000LL*arc[i][j].risk;
}
int main1(int argc,char**argv){
    AstraTextReader read;if(argc<2||!read.load()||!read.finish()||!freeRun)return 2;
    deadline=argc>2?stod(argv[2]):3.7;
    int tries=argc>3?stoi(argv[3]):8;
    bool cold=string(argv[1])=="-";
    Seq p(n),all(n+1);iota(p.begin(),p.end(),0);iota(all.begin(),all.end(),0);
    if(cold)sort(p.begin(),p.end(),[](int i,int j){return first(job[i],job[j]);});
    else{ifstream src(argv[1]);for(auto&i:p){if(!(src>>i)||i<1||i>n)return 2;i--;}}
    top=eval(p);if(top.bill>capB)return 3;
    best=p;auto init=score(top);setup(Q+(n-1)*90000);
    for(int t=0;t<tries&&sec()<deadline;t++){
        alpha=(t/4)%3==0?1.0:(t/4)%3==1?.5:2.;
        mode=t%4;
        if(t>0||!cold)setup(Q+top.arcs.gain);
        Group g;
        if(cold&&t<12)g=parts(p,all);
        else{
            vector<pair<double,int>> w;
            int cut=max(LAST,min(n, int(n*(0.22+.18*((t/12)%4)))));
            for(int i=1;i<n;i++){
                double v=arcw[best[i-1]][best[i]];
                if(t>=12)v+=double(mt()%5000000);
                w.push_back({v,i});
            }
            sort(w.begin(),w.end());Seq cs{0,n};
            for(int i=0;i<min(cut-1,n-1);i++)cs.push_back(w[i].second);
            sort(cs.begin(),cs.end());g=parts(best,cs);
        }
        solve(g);rounds++;
    }
    for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');
    rusage r{};getrusage(RUSAGE_SELF,&r);
    cerr<<setprecision(14)<<"{\"n\":"<<n<<",\"init\":"<<init<<",\"best\":"<<score(top)<<",\"rounds\":"<<rounds<<",\"stages\":"<<stages<<",\"checked\":"<<checked<<",\"merges\":"<<merges<<",\"smaller\":"<<smaller<<",\"bigger\":"<<bigger<<",\"candidates\":"<<candidates<<",\"accepted\":"<<accepted<<",\"sec\":"<<sec()<<",\"rss\":"<<r.ru_maxrss<<"}\n";
    return 0;
}
}
int main(int n,char**v){try{return collect::main1(n,v);}catch(exception&e){cerr<<e.what()<<"\n";return 2;}}
