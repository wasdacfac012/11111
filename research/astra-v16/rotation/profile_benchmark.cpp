// Independent comparison of cubic and subcubic all-pairs constructions.
// All inputs are synthetic. Times include only each order profile construction.
#include "../tight/common.hpp"
#include "order_fast.hpp"
#include "order_profile.hpp"
using namespace routing;
int main(int argc,char**argv){
    int z=argc>1?stoi(argv[1]):30;
    mt19937 rnd(82058099);
    auto original=make_unique<profile::Order>();
    auto quick=make_unique<profile::FastOrder>();auto scan=make_unique<profile::FastOrder>();
    cout<<"sample,n,chains,bound,ordered_pairs,reference_seconds,fast_seconds,scan_seconds,errors\n";
    for(int i=0;i<z;i++){
        n=i<6?500:100+int(rnd()%401);
        int k=(i%6==0?n:i%6==1?2:i%6==2?9:i%6==3?n/3:i%6==4?n/2:1+int(rnd()%n));
        vector<Seq> chain(k);
        for(int j=0;j<n;j++){
            int c=j<k?j:int(rnd()%k);
            chain[c].push_back(j);job[j]={int(rnd()%50001),1+int(rnd()%10000)};
            if(i%5==1)job[j].tok=job[j].fee*(rnd()%6);
            if(i%7==5)job[j].tok=50000,job[j].fee=10000;
            if(i%8==7)job[j].tok=0;
        }
        fixedBill=1LL*10000*200000*n+1LL*50000*10000*n;
        double a=sec();original->init(chain);original->compute();double b=sec();
        quick->compute(chain);double c=sec();scan->compute(chain,true);double d=sec();
        int wrong=original->minBill!=quick->minBill;
        for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(x!=y&&(original->cost[x][y]!=quick->cost[x][y]||original->cost[x][y]!=scan->cost[x][y]))++wrong;
        cout<<i+1<<','<<n<<','<<k<<','<<quick->minBill<<','<<n*(n-1)<<','<<b-a<<','<<c-b<<','<<d-c<<','<<wrong<<endl;
        if(wrong)return 1;
    }
}
