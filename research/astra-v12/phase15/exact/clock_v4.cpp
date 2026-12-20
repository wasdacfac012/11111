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
struct Pref{int i,j,k;};
vector<Pref> preprice;
int dbase; 
vector<double> taupref,gpref;
struct Mode{int x,ix,iy;double a,b,base;};
struct E{int i,j,l,r,at;L w,val;routing::Edge ce; bool active=false;};
vector<E> arcs;
vector<vector<int>> rows,cols;
int dim;
vector<double> init,prices;
struct Term{int x,y,w,j; float a,b;double base;};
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
    dbase=off[n]+(K+1)+n+1;dim=dbase;
    if(!flat){
        for(int i=0;i<n;i++)job[i].tok=d[i];
        c.build(0,0,mu,H,K);
        for(int i=0;i<n;i++)job[i].tok-=4*job[i].fee;
        constant=(mu-M)*(T/M)-charge(c.C-2*(ff*ff-fsq));
    }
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
    for(int i=0;i<n;i++)for(int j:post[i])if(high[i]+d[i]>low[j]){
        preprice.push_back({i,j,dim});dim+=K;
    }
    init.resize(dim);prices.resize(dim);
    for(int q=dbase;q<dim;q++)prices[q]=.085;
    taupref.resize(2*off[n]+2*(K+1));gpref.resize(taupref.size());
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
        arcs.push_back({i,j,l,r,l,G[i][j],0,{}});
        auto &a=arcs.back().ce;
        a.i=i;a.j=j;a.lo=l;a.hi=r;if(!flat)a.price();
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
int O(int i,int k){return off[n]+K+1+off[i]+k;}
void preference(const VD &p){
    fill(taupref.begin(),taupref.end(),0.);
    for(auto e:preprice){
        double v=0;
        for(int k=1;k<=K;k++){
            double u=p[e.k+k-1];v+=u*u;
            taupref[off[e.j]+k]+=v;
            taupref[O(e.i,k)]-=v;
        }
    }
}
L safecharge(const E &e,int x){return flat?0:c.charge(e.ce.val(x));}
void weights(const vector<double>&p, Match& m){
    preference(p);
    vector<L>a(dbase),b(taupref.size());
    auto convert=[](double v){
        if(!(fabs(v)<=1e5))throw runtime_error("dual overflow");
        return llround(v*Scale);
    };
    for(int x=0;x<dbase;x++)a[x]=convert(p[x]);
    // Each precedence multiplier curve is rounded before summing.
    for(auto e:preprice){
        double v=0;
        for(int k=1;k<=K;k++){
            double u=p[e.k+k-1];v+=u*u;L y=convert(v);
            b[off[e.j]+k]+=y;b[O(e.i,k)]-=y;
        }
    }
    for(int i=0;i<=n;i++)for(int k=0;k<=K;k++)
        if(abs(b[off[i]+k])>1000000000000LL || abs(b[O(i,k)])>1000000000000LL)
            throw runtime_error("precedence range");
    // Guard all int64 interpolation arithmetic, including very coarse meshes.
    for(L z:a)if(abs(z)>(1LL<<60)/step)throw runtime_error("clock range");
    for(L z:b)if(abs(z)>(1LL<<60)/step)throw runtime_error("precedence clock range");
    L left[Max],right[Max];
    bool prior=!m.u.empty();
    if(prior&&!flat){
        for(int i=0;i<n;i++){
            left[i]=right[i]=-inf;
            for(int l=low[i];l<=high[i];){
                int r=min(high[i],min((l/step+1)*step-1,((l+d[i])/step+1)*step-d[i]-1));
                int x=clamp(c.anchor[i],l,r);
                L v=c.charge(c.A[i]+2LL*c.P[i]*x+c.Z0(x,0)-c.Z0(x+d[i],1));
                for(int a0:{l,r}){
                    int y=a0+d[i],k=min(K-1,y/step),t=y-k*step,z=O(i,k);
                    left[i]=max(left[i],upward(at(a,i,a0)+b[z]*(step-t)+b[z+1]*t,step)-v);
                    right[i]=max(right[i],upward(at(b,i,a0)-at(a,i,a0),step)-v);
                }
                l=r+1;
            }
        }
    }
    for(auto &e:arcs){
        int i=e.i,j=e.j;
        e.val=-inf;
        if(!prior&&!flat&&preprice.empty()){
            m.w[i][j]=e.val=e.ce.top;e.at=e.ce.m;continue;
        }
        if(prior&&!flat&&i<n&&j<n){
            L v=e.w+left[i]+right[j];
            if(v+m.u[i]+m.v[j]<-Scale*.04){
                m.w[i][j]=e.val=v;e.at=e.ce.m;
                continue;
            }
        }
        auto add=[&](int x){
            int y=x+d[i],k=min(K-1,y/step),t=y-k*step,v=O(i,k);
            return at(a,i,x)-at(a,j,y)+at(b,j,y)+b[v]*(step-t)+b[v+1]*t;
        };
        auto exact=[&](int x){
            L v=e.w+upward(add(x),step)-safecharge(e,x);
            if(v>e.val)e.val=v,e.at=x;
        };
        if(flat){sample(e,exact);}
        else{
            exact(e.ce.m);
            auto solve=[&](int l,int r){
                int k=min(K-1,l/step),h=min(K-1,(l+d[i])/step);
                int u=off[i]+k,v=off[j]+h,z=O(i,h);
                L slope=a[u+1]-a[u]-a[v+1]+a[v]+b[v+1]-b[v]+b[z+1]-b[z];
                L best=e.w+upward(add(slope>=0?r:l),step)-safecharge(e,clamp(e.ce.m,l,r));
                if(best<=e.val)return;
                if(!slope){exact(clamp(e.ce.m,l,r));return;}
                // Find argmax over integer starts in this interval. Integer
                // fixed-point arithmetic. Compare positive forward differences.
                if(abs(slope)>4000000000000LL)throw runtime_error("slope"); Z S=Z(slope)*4*capB;
                Z F=Z(T/M)*mu*step;
                while(l<r){
                    int t=(l+r)/2;L x,y;L f=c.dZ(t,x),g=c.dZ(t+e.ce.d,y);
                    Z val=(Z(e.ce.b)*x+f)*y-Z(g)*x;
                    if(val*F>=S*x*y)r=t;else l=t+1;
                }
                exact(l);
            };
            int l=e.l;
            while(l<=e.r){
               int r=min(e.r,min((l/step+1)*step-1,((l+d[i])/step+1)*step-d[i]-1));
               solve(l,r);l=r+1;
            }
        }
        m.w[i][j]=e.val;
    }
    m.solve();
}
double interp(const vector<double>&a,int i,int x){
    int k=min(K-1,x/step),u=off[i]+k;
    return a[u]+(a[u+1]-a[u])*double(x-k*step)/step;
}
void activate(E&e){
    e.active=true;
    int i=e.i,j=e.j;
    int L=bag[i].size();
    double best=-1e300;
    const VD &p=prices;
    auto run=[&](int x){
        int y=x+d[i]; int u=idx(i,x),v=idx(j,y);
        double a=double(x-(u-off[i])*step)/step,b=double(y-(v-off[j])*step)/step;
        double z=(e.w-safecharge(e,x))/Scale;
        int n1=O(i,v-off[j]);
        double t=z+p[u]+a*(p[u+1]-p[u])-p[v]-b*(p[v+1]-p[v]);
        t+=(1-b)*(taupref[v]+taupref[n1])+b*(taupref[v+1]+taupref[n1+1]);
        if(t<best-.58)return;
        best=max(best,t);
        bag[i].push_back({u,v,n1,colidx(j),float(a),float(b),z});
    };
    if(!flat)run(e.at);
    sample(e,run);
    int used=L;
    for(int u=L;u<(int)bag[i].size();u++){
        auto &a=bag[i][u];double h=a.base+p[a.x]+a.a*(p[a.x+1]-p[a.x])-p[a.y]-a.b*(p[a.y+1]-p[a.y]);
        h+=(1-a.b)*(taupref[a.y]+taupref[a.w])+a.b*(taupref[a.y+1]+taupref[a.w+1]);
        if(h>=best-.58)bag[i][used++]=a;
    }
    bag[i].resize(used);
}
void select(Match&m,int w){
    for(auto&v:bag)v.clear();
    auto process=[&](const vector<int>&r,int k){
        auto a=r;
        if(k<int(a.size()))nth_element(a.begin(),a.begin()+k,a.end(),[&](int x,int y){
              auto red=[&](int i){auto&e=arcs[i];return e.val+m.u[e.i]+m.v[e.j];};
              return red(x)>red(y);
        });
        for(int i=0;i<min(k,int(a.size()));i++)arcs[a[i]].active=true;
    };
    for(int i=0;i<=n;i++){
        process(rows[i],i==n?n:w);process(cols[i],i==n?n:w);
        prices[colidx(i)]=m.v[i]/Scale;
    }
    for(auto&e:arcs)if(e.active)activate(e);
}
double tau;VD prior;
double dot(const VD&a,const VD&b){return inner_product(a.begin(),a.end(),b.begin(),0.0);}
double objective(const VD&p,VD&g){
    preference(p);fill(gpref.begin(),gpref.end(),0.);g.assign(dim,0);double z=0;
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
            h+=(1-a.b)*(taupref[a.y]+taupref[a.w])+a.b*(taupref[a.y+1]+taupref[a.w+1]);tmp[t++]=h;maxy=max(maxy,h);
        }
        double den=0;
        for(auto &h:tmp){double v=(h-maxy)/tau;h=v<-19?0:exp(v);den+=h;}
        z+=maxy+tau*log(den);
        double inv=1./den;t=0;
        for(auto&a:v){
            double h=tmp[t++]*inv;if(h==0)continue;
            g[a.j]+=h;g[a.x]+=(1-a.a)*h;g[a.x+1]+=a.a*h;
            g[a.y]-=(1-a.b)*h;g[a.y+1]-=a.b*h;gpref[a.y]+=(1-a.b)*h;gpref[a.w]+=(1-a.b)*h;gpref[a.y+1]+=a.b*h;gpref[a.w+1]+=a.b*h;
        }
    }
    fill(g.begin()+off[n],g.begin()+off[n]+K+1,0.);
    for(auto e:preprice){
        double h=0;
        for(int k=K;k>=1;k--){
            h+=gpref[off[e.j]+k]-gpref[O(e.i,k)];g[e.k+k-1]=2*p[e.k+k-1]*h;
        }
    }
    for(int j=0;j<dim;j++){
        double d=p[j]-prior[j];z+=.001*d*d;g[j]+=.002*d;
    }
    return z;
}
int train(int iters,double temp,double end){
    tau=temp; prior=prices;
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
    for(double t:{.012,.003,.00075,.0002}){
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
