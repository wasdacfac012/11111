// Signed endpoint allocation, a dual of task-dependent prefix flow.
// This version prices short lists only while fitting; every reported envelope uses the full integer AP.
#define main archive_joint_main
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace splitflow {
using namespace routing;
int H,dim,D,J,S;L constant;double unit=1e6,scale,Sx,tau;
VD prices;
L delta[Max][Max],R[Max][Max],U[Max][Max],V[Max][Max];
bool ok[Max][Max];
struct Opt{int j;double b,y;};
vector<Opt> cand[Max];
double dot(const VD&a,const VD&b){return inner_product(a.begin(),a.end(),b.begin(),0.0);}
void init(){
    D=n*n;J=2*D;dim=J+n+1;S=n;
    Sx=1./sqrt(n);scale=T*.5/double(capB)/unit;
    prices.assign(dim,0.);
    L c2=2*fixedBill;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        L a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
        L d=a-b;c2+=a+b;
        if(preds[j][i]||Hi[i]<=Lo[j]){c2+=d;d=0;}
        else if(preds[i][j]||Hi[j]<=Lo[i]){c2-=d;d=0;}
        delta[i][j]=d;delta[j][i]=-d;
        double p=d*scale*.25/Sx;
        prices[i*n+j]=prices[D+i*n+j]=p;
        prices[j*n+i]=prices[D+j*n+i]=-p;
    }
    constant=-downward(Z(T)*c2,2*capB);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
        if(i==j)continue;
        if(i==n){if(Lo[j]>0)continue;}
        else if(j==n){if(Hi[i]<n-1)continue;}
        else if(preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i]+1,Lo[j])>min(Hi[i]+1,Hi[j]))continue;
        ok[i][j]=true;
        R[i][j]=upward(Z(T)*arc[i][j].gain,H)-20000LL*arc[i][j].risk;
    }
}
L toBill(double x){
    double z=x*Sx/scale;
    if(!isfinite(z)||abs(z)>1e12)throw overflow_error("price magnitude");
    return llround(z);
}
void certify(Match&m){
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        U[i][j]=toBill(prices[i*n+j]);V[i][j]=toBill(prices[D+i*n+j]);
        U[j][i]=toBill(prices[j*n+i]);
        V[j][i]=U[i][j]+V[i][j]-U[j][i]-delta[i][j];
    }
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(ok[i][j]){
        L h=0;
        if(i==n)for(int k=0;k<n;k++)h+=V[j][k];
        else if(j==n)for(int k=0;k<n;k++)h-=U[i][k];
        else if(freeRun){
            for(int k=0;k<n;k++)h-=abs(U[i][k]+V[j][k]);
            h+=abs(U[i][j])+U[i][j]+abs(V[j][i])-V[j][i];
        }else{
            auto before=preds[i]|preds[j],after=succs[i]|succs[j];
            h=U[i][j]-V[j][i];
            for(int k=0;k<n;k++)if(k!=i&&k!=j){
                L v=U[i][k]+V[j][k];
                h+=before[k]?-v:after[k]?v:-abs(v);
            }
        }
        m.w[i][j]=R[i][j]-downward(Z(T)*h,2*capB);
    }
    m.solve();
}
void select(Match&m,int limit){
    for(int i=0;i<=n;i++){
        prices[J+i]=-m.v[i]/unit;
        vector<pair<L,int>> choices;
        for(int j=0;j<=n;j++)if(ok[i][j])choices.push_back({-m.w[i][j]-m.u[i]-m.v[j],j});
        sort(choices.begin(),choices.end());
        cand[i].clear();
        for(int k=0;k<(int)choices.size()&&k<limit;k++){
            int j=choices[k].second;
            cand[i].push_back({j,R[i][j]/unit,0});
        }
    }
}
double objective(const VD&p,VD&grad){
    grad.assign(dim,0.);
    double value=0,cut=tau*.5,ic=1/cut;
    auto *pt=&p[0];auto *g=&grad[0];
    for(int i=0;i<=n;i++){
        double top=-1e100;
        for(auto& e:cand[i]){
            int j=e.j;
            double h=0;
            if(i==n){for(int k=0;k<n;k++)h+=pt[D+j*n+k];}
            else if(j==n){for(int k=0;k<n;k++)h-=pt[i*n+k];}
            else{
                const double*a=pt+i*n,*b=pt+D+j*n;
                auto abs1=[&](double z){
                    double q=min(abs(z),cut);
                    return abs(z)-q+.5*ic*q*q;
                };
                if(freeRun){
                    for(int k=0;k<n;k++)h-=abs1(a[k]+b[k]);
                    h+=abs1(a[j])+a[j]+abs1(b[i])-b[i];
                }else{
                    auto before=preds[i]|preds[j],after=succs[i]|succs[j];
                    h=a[j]-b[i];
                    for(int k=0;k<n;k++)if(k!=i&&k!=j){
                        double z=a[k]+b[k];
                        h+=before[k]?-z:after[k]?z:-abs1(z);
                    }
                }
            }
            e.y=e.b-pt[J+j]-Sx*h;top=max(top,e.y);
        }
        double mass=0;
        for(auto&e:cand[i]){e.y=exp((e.y-top)/tau);mass+=e.y;}
        value+=top+tau*log(mass)+pt[J+i];g[J+i]+=1;
        for(auto&e:cand[i]){
            int j=e.j;double z=e.y/mass;
            if(z<1e-15)continue;
            g[J+j]-=z;z*=Sx;
            if(i==n){for(int k=0;k<n;k++)g[D+j*n+k]-=z;}
            else if(j==n){for(int k=0;k<n;k++)g[i*n+k]+=z;}
            else{
                const double*a=pt+i*n,*b=pt+D+j*n;
                double*ga=g+i*n,*gb=g+D+j*n;
                auto slope=[&](double x){return max(-1.,min(1.,x*ic));};
                if(freeRun){
                    for(int k=0;k<n;k++){
                        double r=z*slope(a[k]+b[k]);
                        ga[k]+=r;gb[k]+=r;
                    }
                    ga[j]-=z*(1+slope(a[j]));gb[i]+=z*(1-slope(b[i]));
                }else{
                    auto before=preds[i]|preds[j],after=succs[i]|succs[j];
                    ga[j]-=z;gb[i]+=z;
                    for(int k=0;k<n;k++)if(k!=i&&k!=j){
                        double r=z*(before[k]?1.:after[k]?-1.:slope(a[k]+b[k]));
                        ga[k]+=r;gb[k]+=r;
                    }
                }
            }
        }
    }
    for(int i=0;i<n;i++){
        g[i*n+i]=g[D+i*n+i]=0;
        for(int j=i+1;j<n;j++){
            int a=i*n+j,b=j*n+i;
            double d=.25*(g[a]+g[D+a]-g[b]-g[D+b]);
            g[a]-=d;g[D+a]-=d;g[b]+=d;g[D+b]+=d;
        }
    }
    return value;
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
            h.r=1/den;diag=den/dot(h.h,h.h);mem.push_back(move(h));if(mem.size()>4)mem.pop_front();
        }
        value=nv;prices.swap(nx);g.swap(ng);
    }
    return t;
}
int run(int argc,char**argv){
    AstraTextReader rd;if(!rd.load()||!rd.finish()||argc<2||n<2)return 2;
    Seq anchor(n);ifstream f(argv[1]);for(int&i:anchor){if(!(f>>i)||i<1||i>n)return 2;--i;}
    auto e=eval(anchor);if(e.bill>capB)return 2;
    H=Q+e.arcs.gain;if(H<=0)return 3;
    int iters=argc>2?stoi(argv[2]):60;
    double end=argc>3?stod(argv[3]):3.3;
    int w=argc>4?stoi(argv[4]):16;
    if(w<1||w>n+100)return 2;
    init();Match m(n+1);certify(m);
    L target=downward(Z(T)*e.arcs.gain,H)-20000LL*e.arcs.risk-upward(Z(T)*e.bill,capB);
    L best=m.score+constant,base=best;
    int trials=0;
    if(best<target)throw runtime_error("invalid first");
    VD saved=prices;
    for(double t:{.35,.11,.035,.011,.0035}){
        if(iters<=0||sec()>end)break;
        select(m,w);trials+=train(iters,t,end);
        certify(m);
        if(m.score+constant<target)throw runtime_error("invalid");
        if(m.score+constant<best){best=m.score+constant;saved=prices;}
        cerr<<setprecision(8)<<"phase "<<t<<" at "<<sec()<<" ub "<<exact::show(exact::ub(H,m.score+constant))<<"\n";
    }
    if(argc>5){
        prices=saved;certify(m);
        ofstream f(argv[5]);f<<n<<" "<<H<<" "<<constant<<" "<<best<<"\n";
        for(int i=0;i<n;i++){for(int j=0;j<n;j++)f<<U[i][j]<<" "<<V[i][j]<<" ";f<<"\n";}
        for(int i=0;i<=n;i++){for(int j=0;j<=n;j++)f<<m.w[i][j]<<" ";f<<"\n";}
    }
    rusage ru{};getrusage(RUSAGE_SELF,&ru);
    cout<<setprecision(13)<<n<<" "<<H<<" "<<w<<" "<<target<<" "<<base<<" "<<best<<" "<<exact::show(exact::ub(H,base))<<" "<<exact::show(exact::ub(H,best))<<" "<<trials<<" "<<sec()<<" "<<ru.ru_maxrss<<"\n";
    return 0;
}
}
int main(int n,char**v){try{return splitflow::run(n,v);}catch(exception&e){cerr<<e.what()<<"\n";return 2;}}
