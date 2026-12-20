// Independent exhaustive verification of chain-pair transition regrets,
// local adjacency regret lower prices and integer outward-rounded root bound.
#define main astra_joint_unused_main
#include "../old/AstraJoint.cpp"
#undef main
#include "chain_regret_sym.hpp"
#include "chain_regret_rank.hpp"
#include "incremental_assignment.hpp"

using namespace routing;
using chainpair::Model;
using chainpair::Prefix;
using chainpair::RegretArcModel;
using chainpair::SymmetricRegretArcModel;
using chainpair::RegretRankModel;
using chainpair::RegretRankHull;
using astra_inc::Assignment;
using astra_inc::Matrix;
long long permChecked=0,validCount=0,budgetCount=0,deltaChecks=0,edgeChecks=0,dpChecks=0,
    transitions=0,roundChecks=0,rootMatches=0,rangeRejects=0,symTransitions=0,symRankChecks=0,singletonFormula=0;
int curCase=0;
void must(bool ok,const char* msg){if(!ok){cerr<<"FAIL case="<<curCase<<" "<<msg<<"\n";exit(2);}}
bool independentAllowed(const Model& m,int a,int b,int u,int v){
    if(u>=int(m.chains[a].size()))return false;
    int i=m.chains[a][u],t=u+v,other=n-m.chains[a].size()-m.chains[b].size();
    if(t>Hi[i]||t+other<Lo[i])return false;
    for(int z=v;z<int(m.chains[b].size());z++){
        int j=m.chains[b][z];
        if(preds[i][j]||Hi[j]<=Lo[i])return false;
    }
    return true;
}
I64 brutePair(const Model& m,int a,int b,int u,int v){
    auto &A=m.chains[a],&B=m.chains[b];
    if(u==int(A.size())&&v==int(B.size()))return 0;
    I64 ans=routing::INF;
    if(independentAllowed(m,a,b,u,v)){
        I64 z=brutePair(m,a,b,u+1,v);
        if(z<routing::INF){I64 p=0;for(int j=v;j<int(B.size());j++)p+=job[B[j]].fee;
          ans=min(ans,z+job[A[u]].tok*p);}
    }
    if(independentAllowed(m,b,a,v,u)){
        I64 z=brutePair(m,a,b,u,v+1);
        if(z<routing::INF){I64 p=0;for(int j=u;j<int(A.size());j++)p+=job[A[j]].fee;
          ans=min(ans,z+job[B[v]].tok*p);}
    }
    return ans;
}
// Independently enumerate all projected prefixes reaching (u,v).
I64 bruteForward(const Model& m,int a,int b,int u,int v){
    if(!u&&!v)return 0;
    I64 ans=routing::INF;
    auto&A=m.chains[a],&B=m.chains[b];
    if(u&&independentAllowed(m,a,b,u-1,v)){
        I64 z=bruteForward(m,a,b,u-1,v);
        if(z<routing::INF){I64 p=0;for(int j=v;j<int(B.size());j++)p+=job[B[j]].fee;
          ans=min(ans,z+job[A[u-1]].tok*p);}
    }
    if(v&&independentAllowed(m,b,a,v-1,u)){
        I64 z=bruteForward(m,a,b,u,v-1);
        if(z<routing::INF){I64 p=0;for(int j=u;j<int(A.size());j++)p+=job[A[j]].fee;
          ans=min(ans,z+job[B[v-1]].tok*p);}
    }
    return ans;
}
struct RootState {
    I64 mu,cn,base,charged,symmetric;
    shared_ptr<Matrix> W,SW;
};
void one(mt19937_64& rng,int k,ostream& csv){
    n=2+k%7;Q=0;fixedBill=0;capB=0;
    for(int i=0;i<=n;i++){
        preds[i].reset();succs[i].reset();pre[i].clear();post[i].clear();
        for(int j=0;j<=n;j++)arc[i][j]={};
    }
    Seq path(n);iota(path.begin(),path.end(),0);shuffle(path.begin(),path.end(),rng);
    vector<int> pos(n);for(int i=0;i<n;i++)pos[path[i]]=i;
    I64 init=1+rng()%200000;
    for(int i=0;i<n;i++){
        job[i].fee=1+rng()%10000;
        job[i].tok=k%9==0?job[i].fee*4:k%7==0?(rng()%3==0?0:1):rng()%50001;
        I64 outputPrice=1+rng()%10000;
        fixedBill+=init*job[i].fee+job[i].tok*outputPrice;
        Q+=rng()%100001;
        if(k%4==0)Lo[i]=0,Hi[i]=n-1;
        else if(k%4==1)Lo[i]=max(0,pos[i]-int(rng()%2)),Hi[i]=min(n-1,pos[i]+int(rng()%2));
        else if(k%4==2)Lo[i]=rng()%(pos[i]+1),Hi[i]=pos[i]+rng()%(n-pos[i]);
        else Lo[i]=max(0,pos[i]-n/3),Hi[i]=min(n-1,pos[i]+n/3);
    }
    if(k%11==0){ // explicit disjoint chains
        int w=1+k%4;
        for(int j=w;j<n;j++)preds[path[j]].set(path[j-w]);
    }
    int prob[]={0,7,20,44,78};
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
        if(int(rng()%100)<prob[k%5])preds[path[j]].set(path[i]);
    for(int x:path)for(int y=0;y<n;y++)if(preds[y][x])preds[y]|=preds[x];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(preds[j][i])succs[i].set(j);
    if(k%2==0){ // exercise propagated and unpropagated rank bounds
        for(int x:path){
            Lo[x]=max(Lo[x],int(preds[x].count()));
            for(int j=0;j<n;j++)if(preds[j][x])Lo[j]=max(Lo[j],Lo[x]+1);
        }
        for(auto it=path.rbegin();it!=path.rend();++it){
            int x=*it;Hi[x]=min(Hi[x],n-1-int(succs[x].count()));
            for(int j=0;j<n;j++)if(preds[x][j])Hi[j]=min(Hi[j],Hi[x]-1);
        }
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
        arc[i][j].gain=rng()%100001;
        arc[i][j].risk=k%3==0?arc[i][j].gain/100:rng()%1001;
    }
    auto witness=eval(path);must(witness.bill<routing::INF,"witness infeasible");
    capB=witness.bill+(k%4==0?0:k%4==1?rng()%1000000000:k%4==2?1000000000000LL:1);
    Model m;m.build();RegretArcModel rr(m);SymmetricRegretArcModel sr(m);
    RegretRankModel rank(sr);
    vector<RegretRankHull> rh((n+1)*(n+1));
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j)rh[i*(n+1)+j]=rank.arc(i,j);
    int K=m.chains.size();
    I64 LB=fixedBill+m.initialRemaining;
    must(LB<=witness.bill,"root lower > witness");
    for(int a=0;a<K;a++)for(int b=a+1;b<K;b++)
        for(int u=0;u<=int(m.chains[a].size());u++)
          for(int v=0;v<=int(m.chains[b].size());v++){
              must(m.cell(a,b,u,v)==brutePair(m,a,b,u,v),"DP cell != pair enumeration");
              dpChecks++;
          }
    for(int i=0;i<n;i++){
        int a=m.lane[i],u=m.offset[i];
        for(int b=0;b<K;b++)if(a!=b)for(int v=0;v<=int(m.chains[b].size());v++){
            bool legal=independentAllowed(m,a,b,u,v)&&m.cell(a,b,u,v)<routing::INF&&m.cell(a,b,u+1,v)<routing::INF;
            I64 d=rr.regret[i][b][v];
            must((d<routing::INF)==legal,"regret transition admissibility");
            if(legal){
                I64 p=0;for(int z=v;z<int(m.chains[b].size());z++)p+=job[m.chains[b][z]].fee;
                must(d==job[i].tok*p+m.cell(a,b,u+1,v)-m.cell(a,b,u,v)&&d>=0,"transition regret identity");
                transitions++;
            }
        }
    }
    // Independent forward-prefix enumeration plus original suffix delta.
    for(int i=0;i<n;i++){
        int a=m.lane[i],u=m.offset[i];
        for(int b=0;b<K;b++)if(a!=b)for(int v=0;v<=int(m.chains[b].size());v++){
            I64 d=rr.regret[i][b][v],s=sr.regret[i][b][v],
                f=bruteForward(m,a,b,u,v),f2=bruteForward(m,a,b,u+1,v);
            bool legal=d<routing::INF&&f<routing::INF&&f2<routing::INF;
            must((s<routing::INF)==legal,"symmetric transition reachability");
            if(legal){
                I64 p=0;for(int z=v;z<int(m.chains[b].size());z++)p+=job[m.chains[b][z]].fee;
                I64 d2=f+job[i].tok*p-f2;
                must(d2>=0&&s==d+d2,"symmetric transition identity");
                symTransitions++;
            }
        }
    }
    bool singleton=K==n;
    for(int i=0;i<n;i++)singleton&=Lo[i]==0&&Hi[i]==n-1&&preds[i].none();
    if(singleton){
        auto det=[&](int i,int j){return -flip(job[i],job[j]);};
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
            I64 v=2*max<I64>(0,det(i,j));
            for(int b=0;b<n;b++)if(b!=i&&b!=j)
                v+=(abs(det(i,b))+abs(det(j,b))-abs(det(i,b)+det(j,b)))/2;
            must(sr.cost(i,j)==v,"singleton triangle formula");
            singletonFormula++;
        }
    }
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)
        must(rr.cost(i,j)>=0,"negative edge regret");
    int H=max(1,Q+(k%2?witness.arcs.gain:85000*(n-1)));
    vector<RootState> roots;
    I64 bestbase=exact::Perfect,bestcharge=exact::Perfect,bestsym=exact::Perfect;
    for(I64 mu:{1000000LL,1234567LL,2000000LL,14000000LL,100000000LL,1000000000LL}){
        auto a=make_shared<Matrix>(n+1),b=make_shared<Matrix>(n+1),sy=make_shared<Matrix>(n+1);
        bool range=true;
        for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(rr.cost(i,j)<routing::INF){
            I64 v=upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;
            (*a)(i,j)=v;
            I64 charge=downward(Z(T/M)*mu*rr.cost(i,j),2*capB);
            (*b)(i,j)=v-charge;
            if(abs(v)>astra_inc::MAX_WEIGHT || abs(v-charge)>astra_inc::MAX_WEIGHT)range=false;
            if(sr.cost(i,j)<routing::INF){
                I64 sc=downward(Z(T/M)*mu*sr.cost(i,j),4*capB);
                (*sy)(i,j)=v-sc;
                if(abs(v-sc)>astra_inc::MAX_WEIGHT)range=false;
            }
        }
        if(!range){rangeRejects++;continue;}
        Assignment A,B,S;must(A.solve(a)&&B.solve(b)&&S.solve(sy),"root matching infeasible");
        rootMatches++;
        I64 cn=(T/M)*(mu-M)-downward(Z(T/M)*mu*LB,capB);
        must(B.score<=A.score,"charged matching increases");
        I64 base=exact::ub(H,cn+A.score),charged=exact::ub(H,cn+B.score);
        must(charged<=base,"charged score bound increases");
        I64 symmetric=exact::ub(H,cn+S.score);
        must(symmetric<=base&&S.score<=A.score,"symmetric score bound increases");
        bestbase=min(bestbase,base);bestcharge=min(bestcharge,charged);bestsym=min(bestsym,symmetric);
        roots.push_back({mu,cn,base,charged,symmetric,b,sy});
    }
    long long valid=0,feasible=0;
    long double best=0;
    Seq p(n);iota(p.begin(),p.end(),0);
    do{
        permChecked++;
        auto sol=eval(p);if(sol.bill>=routing::INF)continue;
        validCount++;valid++;
        Prefix st(m);
        vector<I64> d(n+1,0),sd(n+1,0);I64 sum=0,totalE=0,ssum=0,stotal=0;
        for(int i:p){
            I64 a=rr.actualTask(i,st.progress),b=sr.actualTask(i,st.progress);
            must(a>=0&&a<routing::INF,"actual step regret invalid");
            must(b>=a&&b<routing::INF,"symmetric actual regret invalid");
            sd[i]=b;ssum+=b;
            I64 before=st.lower(),next=st.next(i);
            must(next<routing::INF&&next-before==a,"prefix next regret discrepancy");
            must(st.take(i)&&st.lower()==next,"prefix take discrepancy");
            d[i]=a;sum+=a;deltaChecks++;
        }
        must(st.lower()==sol.bill&&LB+sum==sol.bill,"bill telescoping discrepancy");
        must(ssum==2*sum,"symmetric telescoping discrepancy");
        int prev=n;
        for(int k=0;k<=n;k++){
            int i=k==n?n:p[k];
            I64 e=rr.cost(prev,i);
            must(e<routing::INF&&e<=d[prev]+d[i],"real arc excludes or overcharges");
            if(prev==n||i==n)must(e==d[prev]+d[i],"dummy arc not exact");
            I64 s=sr.cost(prev,i);
            must(s<routing::INF&&s<=sd[prev]+sd[i],"symmetric arc overcharges");
            if(prev==n||i==n)must(s==sd[prev]+sd[i],"symmetric dummy arc discrepancy");
            I64 v=rh[prev*(n+1)+i].at(k-1);
            must(s<=v&&v<=sd[prev]+sd[i],"symmetric rank hull unsafe");
            symRankChecks++;
            stotal+=s;totalE+=e;edgeChecks++;prev=i;
        }
        must(totalE<=2*sum&&stotal<=4*sum,"sum arc regrets > allowed actual regret");
        // Both feasible and overbudget paths obey the scaled linear inequality.
        for(auto& r:roots){
            I64 w=0,sw=0;prev=n;
            for(int k=0;k<=n;k++){int i=k==n?n:p[k];w+=(*r.W)(prev,i);sw+=(*r.SW)(prev,i);prev=i;}
            Z lhs=Z(r.cn+w)*H*capB;
            Z rhs=Z(T)*sol.arcs.gain*capB-Z(T/500000)*sol.arcs.risk*H*capB
              -Z(T/M)*r.mu*sol.bill*H+Z(T/M)*(r.mu-M)*H*capB;
            must(lhs>=rhs&&Z(r.cn+sw)*H*capB>=rhs,"integer outward rounding inequality");
            roundChecks++;
        }
        if(sol.bill>capB)continue;
        budgetCount++;feasible++;
        long double score=100.L*(Q+sol.arcs.gain)/(Q+100000.L*(n-1))*
          expl(-(long double)sol.bill/capB-(long double)sol.arcs.risk/500000);
        best=max(best,score);
        for(auto& r:roots)
            must((long double)r.charged/T+1e-11L>=score&&(long double)r.symmetric/T+1e-11L>=score,"root score bound unsafe");
    }while(next_permutation(p.begin(),p.end()));
    must(feasible>0,"no feasible witness");
    must((long double)bestcharge/T+1e-11L>=best,"best bound unsafe");
    csv<<curCase<<","<<n<<","<<K<<","<<valid<<","<<feasible<<","<<LB<<","<<setprecision(16)
       <<(double)best<<","<<(double)bestbase/T<<","<<(double)bestcharge/T<<","<<(double)bestsym/T<<"\n";
}
int main(int argc,char**argv){
    int N=argc>1?atoi(argv[1]):560;
    mt19937_64 rng(0x513f82d21ULL);
    ofstream f("phase12/chain_regret_sym_check.csv");
    f<<"case,n,chains,valid,budget_feasible,LB,best,base_ub,regret_ub,symmetric_ub\n";
    for(int k=0;k<N;k++){curCase=k;one(rng,k,f);}
    cout<<"PASS cases="<<N<<" permutations="<<permChecked<<" valid="<<validCount
       <<" feasible="<<budgetCount<<" dp_cells="<<dpChecks<<" transitions="<<transitions
       <<" task_steps="<<deltaChecks<<" real_edges="<<edgeChecks<<" rounding_checks="<<roundChecks
       <<" root_matches="<<rootMatches<<" range_rejects="<<rangeRejects<<" symmetric_transitions="<<symTransitions<<" symmetric_rank_checks="<<symRankChecks<<" singleton_formula="<<singletonFormula<<"\n";
}
