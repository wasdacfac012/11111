// Align two segments of an incumbent using a max-plus grid, then optimize a stable binary redistribution.
// Independent C++17 algorithm, expects an external feasible seed.
#define main archive_joint_main
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace alignmove{
using namespace routing;
using Mask=bitset<Max>;
struct State{
    Mask left;Load a;L bill;Link link;
    Z value;
    int leftsize,la,lb;
};
vector<State> cur,nxt;
int seen[Max][Max][2],idx[Max][Max][2],iter,bestHit;
double fit[Max][Max];int way[Max][Max];L mul;
Seq route,orig,world;
Sol initial,ans;int H;
long long nodes=0,leaves=0,open=0,pruned=0,hits=0,trials=0,sweeps=0,maxShift=0,nchg=0,maxparts=0;
double deadline;
bool full;
mt19937 mt(19990721);
long double score(Sol z){return 100.L*(Q+z.arcs.gain)/(Q+100000.L*(n-1))*expl(-z.arcs.risk/500000.L-(long double)z.bill/capB);}
long double util(Sol z){return logl(Q+z.arcs.gain)-z.arcs.risk/500000.L-(long double)z.bill/capB;}
inline Z key(Link a,L c){return (Z(500000)*a.gain-Z(H)*a.risk)*capB-Z(500000)*H*c*mul;}
double w[Max][Max];
double edge(int a,int b){return w[a][b];}
double merit(int x,int a,int b,int pos,int mode){
    if(pos<Lo[x]||pos>Hi[x])return -1;
    if(a!=n&&preds[a][x])return -1;
    if(b!=n&&preds[x][b])return -1;
    double p=edge(a,x),q=edge(x,b),r=edge(a,b);
    if(mode==0)return max(0.,max(p,q)-r);
    if(mode==1)return max(0.,p+q-r);
    if(mode==2)return max(0.,p-r);
    return max(0.,q-r);
}
int task(int p){return p<0||p>=n?n:orig[p];}
Seq weave(int a,int b,int c,int d,int mode){
    int m=b-a,k=d-c;
    for(int i=0;i<=m;i++)for(int j=0;j<=k;j++){
        if(!i&&!j){fit[i][j]=0;continue;}
        double x=-1e100,y=-1e100;
        if(i)x=fit[i-1][j]+merit(task(a+i-1),task(c+j-1),task(c+j),c+min(j,k-1),mode);
        if(j)y=fit[i][j-1]+merit(task(c+j-1),task(a+i-1),task(a+i),a+min(i,m-1),mode);
        if(x==y){if(mt()&1)x+=1e-12;else y+=1e-12;}
        fit[i][j]=max(x,y);way[i][j]=(x>y?0:1);
    }
    Seq z;
    for(int i=m,j=k;i+j;){
        int side=way[i][j];z.push_back(side?task(c+--j):task(a+--i));
    }
    reverse(z.begin(),z.end());return z;
}
void add(const State&t,int side){
    if(full){nxt.push_back(t);return;}
    int cnt=t.leftsize,last=side?t.la:t.lb;
    if(seen[cnt][last][side]==iter){
        State &q=nxt[idx[cnt][last][side]];
        if(t.value>q.value)q=t;
        pruned++;
    }else{
        seen[cnt][last][side]=iter;idx[cnt][last][side]=nxt.size();nxt.push_back(t);
    }
}
bool solve(int a,int b,int c,int d,int mode,bool dump=false){
    orig=route;auto base=eval(route);H=Q+base.arcs.gain;
    if(base.bill>capB||H<=0)return false;
    if(full&&d-c+b-a>18)throw runtime_error("full limit");
    trials++;
    int m=b-a,k=d-c;
    Seq z=weave(a,b,c,d,mode);
    if(dump){for(int x:z)cerr<<x+1<<" ";cerr<<"\n";}
    Mask start,prior;
    Load middle{},total{};
    for(int i=0;i<a;i++)start.set(orig[i]);
    for(int i=b;i<c;i++){middle=middle+job[orig[i]];prior.set(orig[i]);}
    cur.clear();
    State q{};q.left=start;q.la=task(a-1);q.lb=task(c-1);
    cur.push_back(q);
    for(int j=0;j<m+k;j++){
        nxt.clear();iter++;
        int x=z[j];Load inp=job[x];
        bool right_ok=(prior&succs[x]).none();
        nodes+=cur.size();
        for(auto&t:cur){
            int p=t.leftsize,r=j-p;
            if(p<m&&Lo[x]<=a+p&&a+p<=Hi[x]&&(preds[x]&~t.left).none()){
                L bill=t.bill+t.a.tok*inp.fee+inp.tok*(middle.fee+total.fee-t.a.fee);
                Link h=t.link+arc[t.la][x];
                State v=t;v.left.set(x);v.a=v.a+inp;v.bill=bill;v.leftsize=p+1;v.la=x;v.link=h;v.value=key(h,bill);
                add(v,0);
            }
            if(r<k&&Lo[x]<=c+r&&c+r<=Hi[x]&&right_ok){
                L bill=t.bill+(total.tok+middle.tok)*inp.fee;
                Link h=t.link+arc[t.lb][x];
                State v=t;v.bill=bill;v.lb=x;v.link=h;v.value=key(h,bill);
                add(v,1);
            }
        }
        prior.set(x);total=total+inp;cur.swap(nxt);
        if(cur.empty())break;
        if((j&7)==7&&sec()>deadline)return false;
    }
    for(auto&t:cur){
        leaves++;
        Seq alt=orig;
        int u=a,v=c;
        for(int x:z)if(t.left[x])alt[u++]=x;else alt[v++]=x;
        auto out=eval(alt);
        if(out.bill==INF)throw runtime_error("geometry invalid");
        if(out.bill>capB)continue;
        if(util(out)>util(ans)+1e-18L){
            ans=out;route=alt;hits++;maxShift=max<long long>(maxShift,d-a);
            long int h=0;
            Mask left0;for(int i=a;i<b;i++)left0.set(orig[i]);
            for(int i=a;i<b;i++)h+=!left0[alt[i]];
            maxparts=max<long long>(maxparts,h);
        }
    }
    if(route!=orig)nchg++;
    return true;
}
int program(int argc,char**argv){
    AstraTextReader read;if(argc<2||!read.load()||!read.finish())return 2;
    ifstream f(argv[1]);route.resize(n);for(auto&i:route){if(!(f>>i)||i<1||i>n)return 2;--i;}
    int width=argc>2?stoi(argv[2]):48;
    deadline=argc>3?stod(argv[3]):3.5;
    mul=argc>4?stoi(argv[4]):1;
    int passes=argc>5?stoi(argv[5]):6;
    initial=ans=eval(route);H=Q+initial.arcs.gain;
    if(initial.bill>capB||H<=0)return 2;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]=arc[i][j].gain-H*double(arc[i][j].risk)/500000;
    if(argc>10){
        full=stoi(argv[10]);
        bool ok=solve(stoi(argv[6]),stoi(argv[7]),stoi(argv[8]),stoi(argv[9]),passes,true);
        if(!ok)open++;else sweeps++;
    }else if(n>=3){
        width=min(width,(n-1)/2);
        int stride=max(1,width/2);
        for(int h=0;h<passes&&!open;h++){
            int span=min(n,width*2+1+width*((h/4)%3));
            int m=(span-(span-2*width))/2;
            for(int s=0;s+span<=n;){
                if(sec()>deadline||!solve(s,s+m,s+span-m,s+span,h%4)){open++;break;}
                if(s+span==n)break;
                s=min(n-span,s+stride);
            }
            if(!open)sweeps++;
        }
    }
    for(int i=0;i<n;i++)cout<<route[i]+1<<(i+1==n?'\n':' ');
    rusage ru{};getrusage(RUSAGE_SELF,&ru);
    cerr<<setprecision(16)<<"{\"n\":"<<n<<",\"initial\":"<<score(initial)<<",\"best\":"<<score(ans)<<",\"gain\":"<<score(ans)-score(initial)<<",\"trials\":"<<trials<<",\"sweeps\":"<<sweeps<<",\"pruned\":"<<pruned<<",\"nodes\":"<<nodes<<",\"leaves\":"<<leaves<<",\"hits\":"<<hits<<",\"open\":"<<open<<",\"maxshift\":"<<maxShift<<",\"nchg\":"<<nchg<<",\"maxparts\":"<<maxparts<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<"}\n";
    return 0;
}
}
int main(int n,char**v){try{return alignmove::program(n,v);}catch(exception&e){cerr<<e.what()<<"\n";return 2;}}
