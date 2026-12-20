double probe[505][505];
#define main bridge_main
#include "observed.hpp"
#undef main
using namespace bridge;
using LD=long double;
namespace verify {
constexpr int D=10;
using Small=array<LD,D>;
using Mat=array<Small,D>;
LD inf=1e100L;
void require(bool ok,const char* line){if(!ok){fprintf(stderr,"FAILED %s\n",line);abort();}}
void cmp(LD a,LD b,LD &err,const char *name,LD tol=1e-8L){
    err=max(err,fabsl(a-b));
    if(!(fabsl(a-b)<tol)){fprintf(stderr,"%.17Lg %.17Lg\n",a,b);require(false,name);}
}
I64 smith;LD h,d;
LD edge(int u,int v){
    if(u>=n)return 0;
    return arc[u][v].gain*.001L-h*arc[u][v].risk/500000000.L;
}
bool permitted(int u,int v){
    if(u==v||preds[u][v])return false;
    for(int i=0;i<n;i++)if(preds[v][i]&&preds[i][u])return false;
    return true;
}
struct Run {
    int cntS=0,cntW=0,perms=0,proj=0,fits=0;
    LD cs=0,ws=0,dc=0,dw=0,dg=0,dp=0,minUnary=inf,minGap=inf,minPrefix=inf,minLog=inf,actual=0;
    Mat sp{},wp{},sv{},P{};
    Small suf{};
    // Direct enumeration of all strictly increasing position assignments for a chain suffix.
    void sched(){
        for(int c=0;c<k;c++)for(int i0=0;i0<len[c];i0++)for(int t0=0;t0<=n;t0++){
            int u0=ch[c][i0];LD den=0,take=0;
            bool full=!t0&&!i0;int pos[D]{};
            auto rec=[&](auto self,int i,int t,LD z)->void{
                if(i==len[c]){
                    LD f=expl(z/T);den+=f;
                    if(pos[i0]==t0)take+=f;
                    if(full){cntS++;for(int j=0;j<len[c];j++)sp[pos[j]][ch[c][j]]+=f;}
                    return;
                }
                int u=ch[c][i];
                for(int r=max(t,Lo[u]);r<=Hi[u];r++){
                    pos[i]=r;self(self,i+1,r+1,z-P[r][u]-unary[r][u]);
                }
            };
            rec(rec,i0,t0,0);
            if(den==0){require(chainV[t0][u0]<neg/2,"impossible schedule");continue;}
            sv[t0][u0]=T*logl(den);
            cmp(sv[t0][u0],chainV[t0][u0],dc,"chain suffix");
            if(t0<n)cmp(take/den,acceptX[t0][u0],dc,"chain take");
            if(full){
                cs+=sv[0][u0];
                for(int i=0;i<len[c];i++){
                    int u=ch[c][i];for(int t=0;t<n;t++)sp[t][u]/=den;
                }
            }
        }
        for(int t=0;t<n;t++)for(int u=0;u<n;u++)cmp(sp[t][u],marg[t][u],dc,"chain posterior");
    }
    // Enumerate Markov suffix strings directly. Revisits at nonadjacent times are allowed.
    void strings(){
        for(int t0=n-1;t0>=0;t0--){
            LD den=0;Small first{};int p[D]{};
            auto rec=[&](auto self,int t,LD z)->void{
                if(t==n){
                    LD f=expl(z/T);den+=f;first[p[t0]]+=f;
                    if(!t0){cntW++;for(int i=0;i<n;i++)wp[i][p[i]]+=f;}
                    return;
                }
                for(int u=0;u<n;u++)if(t>=Lo[u]&&t<=Hi[u]&&(t==t0||permitted(p[t-1],u))){
                    p[t]=u;self(self,t+1,z+P[t][u]+(t==t0?0:edge(p[t-1],u)));
                }
            };
            rec(rec,t0,0);
            require(den>0,"nonempty suffix");
            suf[t0]=T*logl(den);
            for(int u=0;u<n;u++){
                cmp(bw[t0][u],first[u]/den,dw,"backward");
                if(first[u]>0)cmp(walk[t0][u]+suf[t0+1],T*logl(first[u])-P[t0][u],dw,"conditional walk");
                else if(Lo[u]<=t0&&t0<=Hi[u])require(walk[t0][u]<-400*T,"unreachable walk");
            }
            if(!t0){
                ws=suf[0];
                for(int i=0;i<n;i++)for(int u=0;u<n;u++){
                    wp[i][u]/=den;cmp(wp[i][u],probe[i][u],dw,"forward posterior");
                }
            }
        }
    }
    void projected(){
        Seq p(n);iota(p.begin(),p.end(),0);
        do{
            perms++;
            auto val=routing::eval(p);if(val.bill==INF)continue;
            proj++;
            int num[K]{};LD tax=0,uni=0,trav=0,xc=0,xw=0,lower=inf;
            for(int t=0;t<n;t++){
                int u=p[t];require(ch[owner[u]][num[owner[u]]]==u,"chain order");
                if(t)require(permitted(p[t-1],u),"walk projection");
                LD cur=0;
                for(int c=0;c<k;c++){
                    require(num[c]>=need[u][c],"cross-chain demand");
                    cur+=cost[u][c][num[c]];
                }
                LD independent=0;
                for(int r=0;r<n;r++){
                    int v=p[r];I64 x=job[v].tok*job[u].fee-job[u].tok*job[v].fee;
                    independent+=max<I64>(0,r<t?x:-x)*d/2;
                }
                cmp(cur,independent,dp,"tax");
                minUnary=min(minUnary,cur-unary[t][u]);
                require(unary[t][u]>=0 && cur+1e-8L>=unary[t][u],"unary bound");
                LD e=edge(t?p[t-1]:n,u);
                cmp(e,travel[t?p[t-1]:n][u],dp,"adjacency");
                tax+=cur;uni+=unary[t][u];trav+=e;xc-=P[t][u]+unary[t][u];xw+=P[t][u]+e;
                num[owner[u]]++;
                LD ub=trav-tax+walk[t][u]+suf[t+1];
                for(int j=0;j<k;j++)ub+=chainV[t+1][ch[j][num[j]]];
                lower=min(lower,ub);
            }
            LD target=val.arcs.gain*.001L-val.arcs.risk*h/500000000.L-d*(val.bill-smith);
            cmp(tax,d*(val.bill-smith),dp,"bill identity");
            cmp(xc+xw,trav-uni,dp,"cancel price");
            require(xc<=cs+1e-8L&&xw<=ws+1e-8L,"projection terms");
            minGap=min(minGap,cs+ws-target);
            minPrefix=min(minPrefix,lower-target);
            if(val.bill<=capB){
                fits++;
                LD y=Q+val.arcs.gain,scale=Q+100000.L*(n-1);
                LD logscore=logl(100*y/scale)-val.arcs.risk/500000.L-LD(val.bill)/capB;
                LD logbound=logl(100*h/scale)-1+Q/h-LD(smith)/capB+(cs+ws)*1000/h;
                minLog=min(minLog,logbound-logscore);
                actual=max(actual,expl(logscore));
            }
        }while(next_permutation(p.begin(),p.end()));
        require(fits>0&&minGap>=-1e-8L&&minPrefix>=-1e-8L&&minLog>=-1e-8L,"valid upper");
    }
    void run(int seed,string family,int phase){
        int numNeg=0,numPos=0;
        for(int i=0;i<n;i++)for(int u=0;u<n;u++){
            probe[i][u]=0;P[i][u]=price[i][u];numNeg+=P[i][u]<0;numPos+=P[i][u]>0;
        }
        LD reported=prices(false);
        sched();strings();cmp(cs+ws,reported,dp,"dual");projected();
        // Compare the raw price update against exact marginals as well as a finite difference.
        int x=0,y=0;
        for(int i=0;i<n;i++)for(int u=0;u<n;u++)if(abs(wp[i][u]-sp[i][u])>abs(wp[x][y]-sp[x][y]))x=i,y=u;
        double ep=1e-4;
        price[x][y]=P[x][y]+ep;LD plus=prices(false);
        price[x][y]=P[x][y]-ep;LD minus=prices(false);
        price[x][y]=P[x][y];
        cmp((plus-minus)/(2*ep),wp[x][y]-sp[x][y],dg,"gradient",1e-6L);
        cmp(prices(true),reported,dp,"same objective before update");
        for(int i=0;i<n;i++)for(int u=0;u<n;u++){
            LD edit=.18L*T*clamp(logl((1e-12L+sp[i][u])/(1e-12L+wp[i][u])),-4.L,4.L);
            cmp(price[i][u],P[i][u]+edit,dp,"price update",1e-6L);
            require((price[i][u]-P[i][u])*(wp[i][u]-sp[i][u])<=1e-9L,"descent direction");
        }
        LD upper=100*h/(Q+100000.L*(n-1))*expl(-1+Q/h-LD(smith)/capB+(cs+ws)*1000/h);
        cout<<setprecision(17)<<seed<<','<<family<<','<<n<<','<<k<<','<<T<<','<<phase<<','<<cntS<<','<<cntW<<','<<perms<<','<<proj<<','<<fits<<','<<numNeg<<','<<numPos<<','<<dc<<','<<dw<<','<<dg<<','<<dp<<','<<minUnary<<','<<minGap<<','<<minPrefix<<','<<minLog<<','<<upper<<','<<actual<<'\n';
    }
};
}
int main(int argc,char**argv){
    using namespace verify;
    int seed=atoi(argv[1]);mt19937 g(seed);AstraTextReader input;
    require(input.load()&&input.finish()&&n>=2&&n<=7&&cover(),"input");
    prepare();h=Q+57000.L*(n-1);d=h/(1000.L*capB);
    smith=fixedBill;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)smith+=min(job[i].tok*job[j].fee,job[j].tok*job[i].fee);
    for(int phase=0;phase<5;phase++){
        T=phase==1?3.25:(phase==2?11:8);
        if(phase<4)for(int i=0;i<n;i++)for(int u=0;u<n;u++){
            double w=1+(g()%2100)*.01;
            price[i][u]=(phase==0?0:phase==1?w:phase==2?-w:((i+u)%2?w:-w));
        }
        Run trial;trial.run(seed,argv[2],phase);
    }
}
