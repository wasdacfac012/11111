// Offline study of recovering positions from a reduced assignment matrix.
// Input instance and RC only. Each candidate is checked before it can be output.
#include "../../tight/common.hpp"
#define GSD_LIBRARY
namespace exchange {
#include "gsd.cpp"
}
using namespace routing;
using C=complex<double>;
using B=bitset<Max>;
double W[Max][Max],field[Max][Max],omega;
I64 R[Max][Max],extra[Max][Max],lower,initial[Max];
int center[Max],goal[Max];
struct Edge {int i,j;double w;};
vector<Edge> links;
double scale;
void setup() {
    omega=2*acos(-1.)/(n+1);
    Seq smith(n);iota(smith.begin(),smith.end(),0);
    stable_sort(smith.begin(),smith.end(),[](int i,int j){return flip(job[i],job[j])>0;});
    lower=fixedBill;
    for(int i=0;i<n;i++) {
        int j=smith[i];
        double rank=flat?(Lo[j]+Hi[j])*.5:clamp(i,Lo[j],Hi[j]);
        center[j]=round(rank);
        for(int x=0;x<n;++x)if(x!=j){
            I64 p=job[j].tok*job[x].fee,q=job[x].tok*job[j].fee;
            I64 c=preds[j][x]?q:preds[x][j]?p:min(p,q);
            if(j<x)lower+=c;
            if(!preds[j][x])initial[j]+=(extra[j][x]=p-c);
        }
    }
    center[n]=n;
    vector<I64> scales;
    for(int i=0;i<=n;++i){
        vector<I64> row;
        for(int j=0;j<=n;++j)if(R[i][j]>=0)row.push_back(R[i][j]);
        if(row.empty())throw runtime_error("empty row");
        sort(row.begin(),row.end());scales.push_back(row[min<int>(row.size()-1,4)]);
    }
    sort(scales.begin(),scales.end());scale=max(1.,scales[n/2]*.65);
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)
        W[i][j]=R[i][j]<0?0:exp(-min(80.,R[i][j]/scale));
    for(int step=0;step<15;++step){
        for(int i=0;i<=n;++i){
            double s=0;for(int j=0;j<=n;++j)s+=W[i][j];
            if(!(s>0))throw runtime_error("no support");
            for(int j=0;j<=n;++j)W[i][j]/=s;
        }
        for(int j=0;j<=n;++j){
            double s=0;for(int i=0;i<=n;++i)s+=W[i][j];
            if(!(s>0))throw runtime_error("no support");
            for(int i=0;i<=n;++i)W[i][j]/=s;
        }
    }
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)if(W[i][j]>1e-5)links.push_back({i,j,W[i][j]});
}
void phase(int mode){
    for(int i=0;i<n;++i)fill_n(field[i],n,0.);
    for(int h:{1,3,7,15}){
        C rot=polar(1.,omega*h),base[Max],z[Max],next[Max];
        for(int i=0;i<=n;++i)z[i]=base[i]=polar(1.,center[i]*omega*h);
        for(int iter=0;iter<(mode?48:0);++iter){
            for(int i=0;i<=n;++i)next[i]=z[i]+.18*base[i];
            for(auto [i,j,w]:links){
                next[i]+=w*conj(rot)*z[j];
                next[j]+=w*rot*z[i];
            }
            for(int i=0;i<n;++i)z[i]=abs(next[i])>1e-9?next[i]/abs(next[i]):base[i];
        }
        for(int t=0;t<n;++t) {
            C reg=polar(1.,t*omega*h);
            for(int i=0;i<n;++i)field[i][t]+=(1.-real(z[i]*conj(reg)))/double(h);
        }
    }
    exchange::Graph g(n-1);exchange::Matrix d(n,exchange::Vec(n,exchange::INF));
    vector<int> target;
    for(int i=0;i<n;++i)for(int t=Lo[i];t<=Hi[i];++t)d[i][t]=llround(1e8*field[i][t]);
    g.minAssign(d,target);copy(target.begin(),target.end(),goal);
}
Seq construct(bool edge){
    Seq p;B used;
    vector<I64> inc(initial,initial+n);
    I64 bill=lower;
    int prev=n;
    for(int t=0;t<n;++t){
        int best=-1,deadline=n-1;double val=1e100;
        int due[Max]={};
        for(int i=0;i<n;i++)if(!used[i])++due[Hi[i]];
        for(int a=t,b=0;a<n;++a)if((b+=due[a])>=a-t+1){deadline=a;break;}
        for(int i=0;i<n;i++)if(!used[i]&&Lo[i]<=t&&t<=Hi[i]&&Hi[i]<=deadline
            &&(preds[i]&~used).none()&&bill+inc[i]<=capB){
            double z=goal[i]-t;
            if(edge)z+=9.*(R[prev][i]<0?100.:min(100.,R[prev][i]/scale));
            if(z<val)val=z,best=i;
        }
        if(best<0)return {};
        bill+=inc[best];prev=best;used.set(best);p.push_back(best);
        for(int i=0;i<n;i++)inc[i]-=extra[i][best];
    }
    if(eval(p).bill!=bill)throw logic_error("bill check");
    return p;
}
int main(int argc,char**argv){
    if(argc!=3)return 2;
    AstraTextReader input;if(!input.load()||!input.finish()||n<2)return 3;
    ifstream f(argv[1]);int total,dummy;
    if(!(f>>total>>dummy)||total!=n+1||dummy!=n)return 4;
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)if(!(f>>R[i][j]))return 5;
    setup();
    for(int mode:{0,1}){
        phase(mode);
        ofstream pos(string(argv[2])+"."+to_string(mode)+".pos");
        for(int i=0;i<n;++i)pos<<goal[i]<<' ';
        for(int e:{0,1}){
            auto p=construct(e);
            if(p.empty())continue;
            if(eval(p).bill>capB)throw logic_error("validation");
            ofstream out(string(argv[2])+"."+to_string(mode)+to_string(e)+".out");
            for(int i:p)out<<i+1<<' ';
            out<<'\n';
        }
    }
}
