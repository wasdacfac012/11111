// Strict cost-based domain propagation for joint layered path + 2 AP factors.
// Independent from participant code. See group_report.md.
#define main AstraGroupPath_main
#include "AstraGroupPath.cpp"
#undef main
struct HallResult{bool infeasible=false;int rounds=0;long long arcRemoved=0,nodeRemoved=0;I lastBase=0;};
// Returns -1 if no perfect matching. Otherwise remove all cells unsupported
// by any perfect matching at threshold. Standard alternating cycle criterion.
int gac(vector<I>&orig,const vector<I>&M,int n,I threshold){
 vector<int>mr(n,-1),mc(n,-1),dist(n);int k=0;
 while(k<n){queue<int>q;fill(dist.begin(),dist.end(),-1);for(int i=0;i<n;i++)if(mr[i]<0){q.push(i);dist[i]=0;}
  bool reach=false;while(!q.empty()){int i=q.front();q.pop();for(int j=0;j<n;j++)if(M[i*n+j]<=threshold){int h=mc[j];if(h<0)reach=true;else if(dist[h]<0){dist[h]=dist[i]+1;q.push(h);}}}if(!reach)return -1;
  auto dfs=[&](auto&&self,int i)->bool{for(int j=0;j<n;j++)if(M[i*n+j]<=threshold){int h=mc[j];if(h<0||(dist[h]==dist[i]+1&&self(self,h))){mr[i]=j;mc[j]=i;return true;}}dist[i]=-1;return false;};
  int inc=0;for(int i=0;i<n;i++)if(mr[i]<0&&dfs(dfs,i))inc++;if(!inc)return -1;k+=inc;
 }
 vector<int>num(n,-1),lw(n),scc(n,-1),st;vector<uint8_t>inst(n);int tic=0,cc=0;
 auto tar=[&](auto&&self,int u)->void{num[u]=lw[u]=tic++;st.push_back(u);inst[u]=1;
  for(int j=0;j<n;j++)if(M[u*n+j]<=threshold){int v=mc[j];if(num[v]<0){self(self,v);lw[u]=min(lw[u],lw[v]);}else if(inst[v])lw[u]=min(lw[u],num[v]);}
  if(lw[u]==num[u]){while(1){int v=st.back();st.pop_back();inst[v]=0;scc[v]=cc;if(u==v)break;}cc++;}
 };
 for(int i=0;i<n;i++)if(num[i]<0)tar(tar,i);
 int removed=0;for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(orig[i*n+j]!=FORB&&(M[i*n+j]>threshold||scc[i]!=scc[mc[j]])){orig[i*n+j]=FORB;removed++;}
 return removed;
}
// Every true cost<=T path survives each round because it induces both perfect
// matchings and is included in each arc/slot support min-marginal.
HallResult hall(Input&in,I T,int rounds){HallResult ans;for(int r=0;r<rounds;r++){ans.rounds++;Layer lay(in);ans.lastBase=lay.base;if(lay.base>T){ans.infeasible=true;break;}
 int a=gac(in.A,lay.arc,in.n+1,T);if(a<0){ans.infeasible=true;break;}ans.arcRemoved+=a;
 int d=gac(in.D,lay.node,in.n,T);if(d<0){ans.infeasible=true;break;}ans.nodeRemoved+=d;
 if(!a&&!d)break;
 }return ans;}
int hallMain(int argc,char**argv){if(argc<2)return 2;Input in;if(!in.read(argv[1]))return 3;Layer l(in);I gap=in.cost(in.witness),base=max(bottleneck(l.arc,in.n+1),bottleneck(l.node,in.n));if(base>gap)throw "invalid root";
 int rounds=argc>2?atoi(argv[2]):5;I step=argc>3?stoll(argv[3]):1000000;int trials=argc>4?atoi(argv[4]):5;I lb=base,ub=gap;
 auto t0=chrono::steady_clock::now();auto sec=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 cout<<"base "<<l.base<<" bottleneck "<<base<<" witness "<<gap<<endl;
 for(int k=0;k<trials&&lb<ub;k++){I T=min(ub-1,lb+step-1);Input cp=in;auto r=hall(cp,T,rounds);if(r.infeasible){lb=T+1;step=min(step*2,ub-lb);}else{ub=T;step=max<I>(1,(ub-lb)/2);} // ub is highest unrefuted search threshold, NOT a true upper bound; lb cert only
  cout<<"target "<<T<<" infeas "<<r.infeasible<<" rounds "<<r.rounds<<" arc_deleted "<<r.arcRemoved<<" node_deleted "<<r.nodeRemoved<<" last_base "<<r.lastBase<<" proven "<<lb<<" next_limit "<<ub<<" sec "<<sec()<<endl;
 }cout<<"certified "<<lb<<" sec "<<sec()<<endl;return 0;}
#ifndef HALL_NO_MAIN
int main(int argc,char**argv){return hallMain(argc,argv);}
#endif
