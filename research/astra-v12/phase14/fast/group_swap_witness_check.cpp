#define GROUP_SWAP_NOMAIN
#include "group_swap_witness.cpp"
int main(){mt19937 rng(20261231);long long legal=0,optChecks=0,moves=0,rounds=0,removed=0,elig=0,dead=0;for(int n=2;n<=7;n++)for(int it=0;it<100;it++){
 Input in;in.n=n;in.A.resize((n+1)*(n+1));in.D.resize(n*n);in.witness.resize(n);iota(in.witness.begin(),in.witness.end(),0);shuffle(in.witness.begin(),in.witness.end(),rng);
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)in.A[i*(n+1)+j]=(i==j||rng()%5==0)?FORB:rng()%25;
 for(auto &x:in.D)x=rng()%4==0?FORB:rng()%25;
 int last=n;for(int t=0;t<n;t++){int j=in.witness[t];if(in.A[last*(n+1)+j]==FORB)in.A[last*(n+1)+j]=rng()%25;if(in.D[j*n+t]==FORB)in.D[j*n+t]=rng()%25;last=j;}if(in.A[last*(n+1)+n]==FORB)in.A[last*(n+1)+n]=rng()%25;
 Actual a(n);a.Q=rng()%500000;for(int i=0;i<n;i++){a.o[i]=rng()%50001;a.p[i]=1+rng()%10000;a.price[i]=1+rng()%10000;for(int j=0;j<n;j++){a.G[i*(n+1)+j]=rng()%100001;a.R[i*(n+1)+j]=rng()%1001;}}for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(rng()%6==0)a.ord.pred[in.witness[j]].set(in.witness[i]);a.ord.finish();a.initial=1+rng()%200000;a.B=a.bill(in.witness)+rng()%1000000000;
 vector<pair<vector<int32_t>,I>>opts;long double best=-1;vector<int32_t>p(n);iota(p.begin(),p.end(),0);do{if(!a.legal(p))continue;legal++;auto score=a.score(p);if(score>best+1e-9){best=score;opts.clear();}if(fabsl(score-best)<1e-9)opts.push_back({p,in.cost(p)});
   for(int t=1;t<n;t++)if(a.dominates(t,t==1?n:p[t-2],p[t-1],p[t],t==n-1?n:p[t+1])){auto q=p;swap(q[t-1],q[t]);if(!a.legal(q)||!(a.score(q)>score))throw logic_error("unsafe dominant move");moves++;}
 }while(next_permutation(p.begin(),p.end()));
 // Raw A/D are arbitrary artificial costs not necessarily upper-bound matrices.
 // Test preservation of every true global optimum which is allowed by the raw graph and target.
 Layer l(in);I b=max(bottleneck(l.node,n),bottleneck(l.arc,n+1));for(I target:{b,in.cost(in.witness),b+100})if(target>=l.base&&target-l.base<CINF-1){Corridor co(l,target);for(int z=0;z<4;z++){auto old=co.E;auto r=swapRound(co,a,64);rounds++;removed+=r.removed;elig+=r.eligible;dead+=r.incompatible;
   for(auto &opt:opts)if(opt.second<=target){int prev=n;for(int t=0;t<=n;t++){int j=t==n?n:opt.first[t];bool found=false;for(auto e:co.edges[t])if(e.from==prev&&e.to==j){found=true;break;}if(!found)throw logic_error("deleted true optimal route");prev=j;}optChecks++;}if(old==co.E)break;
 }}
 }cout<<"cases 600 legal_routes "<<legal<<" dominates_moves "<<moves<<" optimum_survivor_checks "<<optChecks<<" rounds "<<rounds<<" eligible_edges "<<elig<<" removed_edges "<<removed<<" cost_incompat_contexts "<<dead<<" errors 0\n";
}
