// Exhaustive structural and budget verification on independently generated DAGs.
#define ROTATION_LIBRARY
#include "rotate_route.cpp"
using namespace orbit;
struct Mark{bool feasible=false;};
int main(int argc,char**argv){
    mt19937 rnd(444241776);
    long long trials=0,full=0,legalOrders=0,checks=0,pruned=0,completed=0,certified=0;
    int m=argc>1?stoi(argv[1]):120;
    for(int seed=0;seed<m;++seed){
        n=5+seed%3;N=n+1;
        freeRun=false;answer.clear();best=-1e100;fixedBill=0;
        topo.clear();flat=false;
        for(int i=0;i<=n;++i){
            preds[i].reset();succs[i].reset();
            initialFee[i]=0;orbit::future[i].reset();due[i].reset();
        }
        for(int i=0;i<n;++i){
            topo.push_back(i);
            job[i]={int(rnd()%50),1+int(rnd()%25)};
            Lo[i]=seed%3?rnd()%(i+1):0;
            Hi[i]=seed%3?i+rnd()%(n-i):n-1;
            for(int j=0;j<i;++j)if(rnd()%9<2){
                preds[i]|=preds[j];preds[i].set(j);
            }
            for(int j=0;j<i;++j)if(preds[i][j]){
                Lo[i]=max(Lo[i],Lo[j]+1);succs[j].set(i);
            }
            Lo[i]=max(Lo[i],int(preds[i].count()));
        }
        for(int j=n-1;j>=0;--j){
            Hi[j]=min(Hi[j],n-1-int(succs[j].count()));
            for(int i=j+1;i<n;++i)if(preds[i][j])Hi[j]=min(Hi[j],Hi[i]-1);
        }
        capB=eval(topo).bill+int(rnd()%500)+1;
        invB=1./capB;
        warm();
        Seq p=topo;p.push_back(n);
        vector<unordered_map<uint64_t,Mark>> valid(N);
        do{
            ++full;
            I64 bill=eval(Seq(p.begin(),p.end()-1)).bill;
            if(bill==INF)continue;
            if(bill<=capB)++legalOrders;
            for(int s=0;s<N;++s){
                uint64_t code=1;
                for(int d=0;d<N;++d){
                    code=16*code+p[(s+d)%N];
                    valid[s][code].feasible|=bill<=capB;
                }
            }
        }while(next_permutation(p.begin(),p.end()-1));
        for(int s=0;s<N;++s){
            function<void(uint64_t,int,const WindowState&,const Bill&,bool)> dfs;
            dfs=[&](uint64_t code,int d,const WindowState&a,const Bill&x,bool alive){
                if(d==N){
                    ++completed;
                    if(alive){
                        ++certified;
                        assert(valid[s].at(code).feasible);
                        assert(eval(Seq(p.begin(),p.end()-1)).bill==smithBound+x.fixed);
                    }
                    return;
                }
                int t=(s+d)%N;
                for(int i=t==n?n:0;i<(t==n?N:n);++i)if(!a.used[i]){
                    ++checks;
                    uint64_t next=16*code+i;
                    WindowState b;
                    bool ok;
                    if(t==n)b=a,ok=true;
                    else ok=force(a,i,s,t,b)&&possible(b,s,t);
                    if(ok!=bool(valid[s].count(next))){
                        cerr<<"structure "<<seed<<" "<<s<<" "<<d<<" "<<next<<" "<<ok<<"\n";
                        exit(1);
                    }
                    if(!ok)continue;
                    p[t]=i;
                    Bill y;
                    bool reach=alive&&billShift(x,b,i,s,t,y);
                    if(!reach&&valid[s].at(next).feasible)throw runtime_error("unsafe budget");
                    if(alive&&!reach)++pruned;
                    dfs(next,d+1,b,y,reach);
                }
            };
            dfs(1,0,WindowState(),Bill(),true);
        }
        ++trials;
    }
    cout<<"cases,orders,legal,structural_checks,budget_cuts,structural_leaves,valid_leaves,violations\n"
        <<trials<<','<<full<<','<<legalOrders<<','<<checks<<','<<pruned<<','<<completed<<','<<certified<<",0\n";
}
