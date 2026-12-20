// Independent certificate via the circular maximum-prefix principle.
#include "ledger.hpp"
struct BudgetExceeded {};
long long cap,edgesTested,expanded;
int tariff;
long long visitCount[Max];
int deepest,orderVisit[Max];
bool seen[Max];
struct Cell{int l[Max],r[Max];} dataAt[Max];
bool dfs(int depth,int billed,int cost){
    ++visitCount[depth];deepest=max(depth,deepest);
    if(depth>=k)return true;
    const int x=orderVisit[depth],boundary=(depth+1)*tariff;
    Cell &prev=dataAt[depth],&f=dataAt[depth+1];
    for(auto &e:out[x]){
        const int y=e.y;
        int add=e.c+anchor[y];
        if(add+cost>=boundary)break;
        if(seen[y])continue;
        ++edgesTested;
        if(edgesTested>cap)throw BudgetExceeded();
        L v=billed+add;
        for(int i=0;i<n;++i){
            f.l[i]=min(lim,prev.l[i]+e.left[i]);
            f.r[i]=min(lim,prev.r[i]+e.right[i]);
            v+=min(f.l[i],f.r[i]);
        }
        if(v>=boundary)continue;
        int next=billed+add;
        if(y==n){
            next=int(v);
            fill_n(f.l,n,lim);fill_n(f.r,n,0);
        }else{
            next+=f.r[y];f.l[y]=0;f.r[y]=lim;
        }
        orderVisit[depth+1]=y;
        seen[y]=true;++expanded;
        if(dfs(depth+1,next,int(v)))return true;
        seen[y]=false;
    }
    return false;
}
int main(int argc,char**argv){
    try{
        ensure(argc==6,"usage: rotate adaptive.nums anchor.cert k rate max_trials");
        AstraTextReader rd;ensure(rd.load()&&rd.finish(),"instance");
        k=stoi(argv[3]);tariff=stoi(argv[4]);cap=stoll(argv[5]);
        ensure(k>=1&&k<n&&k<=96&&tariff>0&&tariff<=300000,"parameters");
        lim=k*tariff;
        ifstream prices(argv[1]);readPrices(prices);
        ifstream cert(argv[2]);string line;getline(cert,line);
        L charge=0;
        for(int i=0;i<=n;++i){
            int x=0,y=0;cert>>x>>y;ensure(cert&&x>=0&&x<=10000000&&y>=0&&y<=10000000,"anchor");
            anchor[i]=x+y;charge+=anchor[i];
        }
        for(int i=0;i<=n;++i)
            sort(out[i].begin(),out[i].end(),[](const Arc& x,const Arc& y){
                return x.c+anchor[x.y]<y.c+anchor[y.y];
            });
        string verdict="proved";
        try{
            for(int i=0;i<=n;++i){
                orderVisit[0]=i;seen[i]=true;
                if(dfs(0,0,0)){verdict="partial_path";break;}
                seen[i]=false;
            }
        }catch(BudgetExceeded&){verdict="stopped";}
        L lower=tariff*(n+1LL)-charge;
        cout<<verdict<<','<<n<<','<<k<<','<<tariff<<','<<lower<<','<<deepest<<','<<edgesTested<<','<<expanded<<',';
        if(verdict=="proved")cout<<exact::show(exact::ub(H,base+ap-max(0LL,lower)));
        cout<<','<<sec()<<"\n";
        for(int i=0;i<=deepest;++i)cerr<<i<<','<<visitCount[i]<<'\n';
    }catch(exception &e){cerr<<e.what()<<"\n";return 2;}
}
