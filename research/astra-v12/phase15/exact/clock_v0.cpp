// V15.  Continuous-clock telescoping arc potentials with dual separation.
// Independent research prototype; reuses user input, integer Hungarian and
// enclosure primitives from old/AstraJoint.cpp, not the previous relaxation.
#define main old_calc_entry
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace pulse {
using namespace routing;
int K,H,step,tot; L mu,constant; int d[Max],low[Max],high[Max];
L fee[Max],G[Max][Max];
int off[Max]; bool dd[Max][Max];
struct Mode{int x,ix,iy;double a,b,base;};
struct E{int i,j,l,r,at;L w,val; bool active=false;};
vector<E> arcs;
vector<vector<int>> rows,cols;
int dim;
vector<double> init,prices;
struct Term{int x,y,j; float a,b;double base;};
vector<vector<Term>> bag;
L charge(L v){return downward(Z(v)*(T/M)*mu,capB);}
void build(){
    static int order[Max];
    L ff=0,fsq=0,smith=fixedBill;
    for(int i=0;i<n;i++) {
        order[i]=i;
        fee[i]=flat?0:job[i].fee;
        ff+=fee[i]; fsq+=fee[i]*fee[i];
        d[i]=flat?1:job[i].tok+4*job[i].fee;
        tot+=d[i];
    }
    if(flat){I64 out=0;for(int i=0;i<n;i++){smith+=out*job[i].fee;out+=job[i].tok;}}
    constant=(mu-M)*(T/M)-charge(smith-2*(ff*ff-fsq));
    step=(tot+K-1)/K; K=(tot+step-1)/step;
    for(int i=0;i<=n;i++)off[i]=i*(K+1);
    dim=off[n]+(K+1)+n+1;prices.resize(dim);init.resize(dim);
    sort(order,order+n,[](int i,int j){return d[i]*fee[j]<d[j]*fee[i];});
    // Initialize gauge from the Smith profile integrated over physical time.
    vector<L> st(n+1),val(n+1),prem(n+1),anchor(n);
    for(int u=0;u<n;u++){
        int i=order[u];st[u+1]=st[u]+d[i];prem[u+1]=prem[u]+fee[i];
        val[u+1]=val[u]+d[i]*(prem[u]+prem[u+1]);anchor[i]=st[u];
    }
    auto V=[&](int a)->double{
        int u=upper_bound(st.begin(),st.end(),a)-st.begin()-1;
        if(u>=n) return val[n]*.5+prem[n]*(a-tot);
        L r=a-st[u];return val[u]*.5+r*prem[u]+.5*r*r*fee[order[u]]/d[order[u]];
    };
    for(int i=0;i<=n;i++){
        for(int k=0;k<=K;k++){
            int x=k*step;double c=V(x);
            if(i<n)c-=.5*(fee[i]*(x-anchor[i])+V(anchor[i]+d[i])-V(anchor[i])+V(x)-V(x+d[i]));
            init[off[i]+k]=-c/capB*(double(mu)/M)*T/Scale;
        }
    }
    // Dummy has two distinct endpoint values. Account for them explicitly.
    sort(order,order+n,[](int i,int j){return d[i]<d[j];});
    for(int i=0;i<n;i++){
        int fix=0,m=0,cnt=0;static int freeD[Max];
        for(int a=0;a<n;a++){
            int j=order[a];if(i==j)continue;
            if(preds[i][j]||Hi[j]<=Lo[i]){fix+=d[j];cnt++;}
            else if(!preds[j][i]&&Hi[i]>Lo[j])freeD[m++]=d[j];
        }
        low[i]=high[i]=fix;
        for(int t=0;t<Lo[i]-cnt;t++)low[i]+=freeD[t];
        for(int t=0;t<min(m,Hi[i]-cnt);t++)high[i]+=freeD[m-1-t];
    }
    rows.resize(n+1);cols.resize(n+1);bag.resize(n+1);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){
        int l=0,r=0;
        if(i==n){if(Lo[j])continue;}
        else if(j==n){if(Hi[i]<n-1)continue;l=r=tot-d[i];}
        else{
            if(preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i]+1,Lo[j])>min(Hi[i]+1,Hi[j]))continue;
            l=max(low[i],low[j]-d[i]);r=min(high[i],high[j]-d[i]);
            if(l>r)continue;
        }
        G[i][j]=upward(Z(T)*arc[i][j].gain,H)-20000LL*arc[i][j].risk;
        rows[i].push_back(arcs.size());cols[j].push_back(arcs.size());
        arcs.push_back({i,j,l,r,l,G[i][j],0});
    }
}
int colidx(int j){return off[n]+K+1+j;}
template<class F> inline void sample(const E&e,F &&f){
    int delta=d[e.i]; f(e.l);
    if(e.r==e.l)return;
    for(int x=(e.l/step+1)*step;x<e.r;x+=step)f(x);
    if(delta%step)for(int x=((e.l+delta)/step+1)*step-delta;x<e.r;x+=step)f(x);
    f(e.r);
}
inline int idx(int i,int x){return off[i]+min(K-1,x/step);}
L at(const vector<L>&a,int i,int x){
    int k=min(K-1,x/step),u=off[i]+k;
    return a[u]*step+(a[u+1]-a[u])*(x-k*step);
}
void weights(const vector<double>&p, Match& m){
    vector<L>a(dim);
    for(int x=0;x<dim;x++){
        if(fabs(p[x]+init[x])>1e5) throw runtime_error("dual overflow");
        a[x]=llround((p[x]+init[x])*Scale);
    }
    L z0=at(a,n,0),zn=at(a,n,tot);
    for(auto &e:arcs){
        int i=e.i,j=e.j;
        e.val=-inf;
        sample(e,[&](int x){
            // Rates, endpoints and node prices are integral; only rounding
            // is done outwards.
            L h=at(a,i,x)-at(a,j,x+d[i]);
            if(i==n)h-=z0;
            if(j==n)h+=zn;
            L v=e.w+upward(h,step)-charge(fee[i]*x);
            if(v>e.val)e.val=v,e.at=x;
        });
        m.w[i][j]=e.val;
    }
    m.solve();
}
double interp(const vector<double>&a,int i,int x){
    int k=min(K-1,x/step),u=off[i]+k;
    return a[u]+(a[u+1]-a[u])*double(x-k*step)/step;
}
void activate(E&e){
    if(e.active)return;e.active=true;
    int i=e.i,j=e.j;
    sample(e,[&](int x){
        int y=x+d[i]; int u=idx(i,x),v=idx(j,y);
        double a=double(x-(u-off[i])*step)/step,b=double(y-(v-off[j])*step)/step;
        double z=(i==n?0:interp(init,i,x))-(j==n?0:interp(init,j,y))+(e.w-charge(fee[i]*x))/Scale;
        bag[i].push_back({u,v,colidx(j),float(a),float(b),z});
    });
}
void select(Match&m,int w){
    auto process=[&](const vector<int>&r,int k){
        auto a=r;
        if(k<int(a.size()))nth_element(a.begin(),a.begin()+k,a.end(),[&](int x,int y){
              auto red=[&](int i){auto&e=arcs[i];return e.val+m.u[e.i]+m.v[e.j];};
              return red(x)>red(y);
        });
        for(int i=0;i<min(k,int(a.size()));i++)activate(arcs[a[i]]);
    };
    for(int i=0;i<=n;i++){
        process(rows[i],i==n?n:w);process(cols[i],i==n?n:w);
        prices[colidx(i)]=m.v[i]/Scale;
    }
}
double tau;
double dot(const VD&a,const VD&b){return inner_product(a.begin(),a.end(),b.begin(),0.0);}
double objective(const VD&p,VD&g){
    g.assign(dim,0);double z=0;
    static vector<double> tmp;
    for(int i=0;i<=n;i++){
        int col=colidx(i);g[col]=-1;z-=p[col];
    }
    for(int i=0;i<=n;i++){
        auto &v=bag[i];
        double maxy=-1e99;
        tmp.resize(v.size());int t=0;
        for(auto &a:v){
            double h=a.base+p[a.j]+p[a.x]+a.a*(p[a.x+1]-p[a.x])-p[a.y]-a.b*(p[a.y+1]-p[a.y]);
            tmp[t++]=h;maxy=max(maxy,h);
        }
        double den=0;
        for(auto &h:tmp){double v=(h-maxy)/tau;h=v<-19?0:exp(v);den+=h;}
        z+=maxy+tau*log(den);
        double inv=1./den;t=0;
        for(auto&a:v){
            double h=tmp[t++]*inv;if(h==0)continue;
            g[a.j]+=h;g[a.x]+=(1-a.a)*h;g[a.x+1]+=a.a*h;
            g[a.y]-=(1-a.b)*h;g[a.y+1]-=a.b*h;
        }
    }
    fill(g.begin()+off[n],g.begin()+off[n]+K+1,0.);
    return z;
}
int train(int iters,double temp,double end){
    tau=temp;
    struct Hist{VD d,h;double r,c;};deque<Hist> mem;
    VD g,ng,dir,nx(dim);double value=objective(prices,g),diag=temp;
    int t=0;
    for(;t<iters&&sec()<end;t++){
        dir=g;
        for(auto it=mem.rbegin();it!=mem.rend();++it){
            it->c=dot(it->d,dir)*it->r;
            for(int x=0;x<dim;x++)dir[x]-=it->c*it->h[x];
        }
        for(auto &x:dir)x*=diag;
        for(auto &it:mem){
            double b=it.c-dot(it.h,dir)*it.r;
            for(int x=0;x<dim;x++)dir[x]+=b*it.d[x];
        }
        double prod=dot(g,dir),step=1;
        if(prod<1e-17)break;
        double nv;
        for(;;){
            for(int x=0;x<dim;x++)nx[x]=prices[x]-step*dir[x];
            nv=objective(nx,ng);
            if(nv<value-.0001*step*prod)break;
            step*=.5;if(step<1e-8)return t;
        }
        Hist h;h.d.resize(dim);h.h.resize(dim);
        for(int x=0;x<dim;x++){h.d[x]=nx[x]-prices[x];h.h[x]=ng[x]-g[x];}
        double den=dot(h.d,h.h);
        if(den>1e-14){
            h.r=1/den;diag=den/dot(h.h,h.h);mem.push_back(move(h));if(mem.size()>10)mem.pop_front();
        }
        value=nv;prices.swap(nx);g.swap(ng);
    }
    return t;
}
int run(int argc,char**argv){
    AstraTextReader rd;if(!rd.load()||!rd.finish()||argc<2||n<2)return 2;
    Seq anchor(n);ifstream f(argv[1]);for(int&i:anchor){if(!(f>>i))return 2;--i;}
    auto e=eval(anchor);if(e.bill>capB)return 2;
    H=Q+e.arcs.gain;if(H<=0)return 3;
    K=argc>2?stoi(argv[2]):36;
    mu=argc>3?stoll(argv[3]):M;
    int iters=argc>4?stoi(argv[4]):120;
    double end=argc>5?stod(argv[5]):3.5;
    int w=argc>6?stoi(argv[6]):8;
    if(K<1||K>300||mu<M||mu>M*100||w<1||w>64)return 2;
    build();Match m(n+1);weights(prices,m);
    L target=downward(Z(T)*e.arcs.gain,H)-20000LL*e.arcs.risk-upward(Z(T)*e.bill,capB);
    L best=m.score+constant,base=best;
    int trials=0;
    if(best<target)throw runtime_error("invalid first");
    for(double t:{.025,.006,.0015,.0003}){
        if(iters<=0||sec()>end)break;
        select(m,w);trials+=train(iters,t,end);
        weights(prices,m);
        if(m.score+constant<target)throw runtime_error("invalid");
        best=min(best,m.score+constant);
        cerr<<setprecision(8)<<"phase "<<t<<" at "<<sec()<<" ub "<<exact::show(exact::ub(H,m.score+constant))<<"\n";
    }
    rusage ru{};getrusage(RUSAGE_SELF,&ru);
    cout<<setprecision(13)<<n<<" "<<H<<" "<<K<<" "<<mu<<" "<<target<<" "<<base<<" "<<best<<" "<<exact::show(exact::ub(H,base))<<" "<<exact::show(exact::ub(H,best))<<" "<<trials<<" "<<sec()<<" "<<ru.ru_maxrss<<"\n";
    return 0;
}
}
int main(int n,char**v){try{return pulse::run(n,v);}catch(exception&e){cerr<<e.what()<<"\n";return 2;}}
