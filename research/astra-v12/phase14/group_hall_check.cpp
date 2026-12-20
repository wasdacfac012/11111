#define HALL_NO_MAIN
#include "group_hall.cpp"
using namespace std;
void ck(bool b,const char*s){if(!b){cerr<<s<<endl;abort();}}
int main(){mt19937 rng(20261226);long long perm=0,matchings=0,edges=0,paths=0,kept=0,cases=0,cert=0;for(int n=2;n<=8;n++)for(int it=0;it<150;it++){
 vector<I>orig(n*n,0),M(n*n);for(I &a:M)a=rng()%4? rng()%20:INF;I T=rng()%20;vector<int>p(n);iota(p.begin(),p.end(),0);vector<int>valid(n*n);bool feasible=false;
 do{perm++;bool good=true;for(int i=0;i<n;i++)if(M[i*n+p[i]]>T){good=false;break;}if(good){feasible=true;matchings++;for(int i=0;i<n;i++)valid[i*n+p[i]]=1;}}while(next_permutation(p.begin(),p.end()));int out=gac(orig,M,n,T);ck((out>=0)==feasible,"matching existence mismatch");if(feasible)for(int i=0;i<n*n;i++){ck((orig[i]!=FORB)==(bool)valid[i],"GAC support mismatch");edges++;}
 }
 for(int n=2;n<=7;n++)for(int it=0;it<200;it++){
 Input in;in.n=n;in.A.resize((n+1)*(n+1));in.D.resize(n*n);in.witness.resize(n);iota(in.witness.begin(),in.witness.end(),0);shuffle(in.witness.begin(),in.witness.end(),rng);
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)in.A[i*(n+1)+j]=(i==j||rng()%5==0)?FORB:rng()%25;
 for(auto &x:in.D)x=rng()%4==0?FORB:rng()%25;
 int last=n;for(int t=0;t<n;t++){int j=in.witness[t];if(in.A[last*(n+1)+j]==FORB)in.A[last*(n+1)+j]=rng()%25;if(in.D[j*n+t]==FORB)in.D[j*n+t]=rng()%25;last=j;}if(in.A[last*(n+1)+n]==FORB)in.A[last*(n+1)+n]=rng()%25;
 vector<int32_t>p(n);iota(p.begin(),p.end(),0);vector<pair<vector<int32_t>,I>> exact;I mincost=INF;do{I c=in.cost(p);if(c<INF){mincost=min(mincost,c);paths++;exact.push_back({p,c});}}while(next_permutation(p.begin(),p.end()));Layer lay(in);I best=max(bottleneck(lay.node,n),bottleneck(lay.arc,n+1));ck(best<=mincost,"bad bottleneck");
 for(I T:{best,mincost,mincost-1,in.cost(in.witness)}){cases++;Input cp=in;auto ans=hall(cp,T,8);if(ans.infeasible){cert++;ck(T<mincost,"false hall cert");}else for(auto &r:exact)if(r.second<=T){ck(cp.cost(r.first)==r.second,"valid route pruned");kept++;}}
 }
 cout<<"matching_cases 1050 perm_tests "<<perm<<" feasible_matchings "<<matchings<<" edge_support_tests "<<edges<<" layered_instances 1200 distinct_routes "<<paths<<" threshold_checks "<<cases<<" infeasible_cert "<<cert<<" survivor_checks "<<kept<<" errors 0\n";
}
