// Cost-corridor conditional arc support propagation, V14 independent diagnostic.
// C++17. Real tasks 0..n-1. Every retained path may still repeat tasks.
#define main old_group_main
#include "../AstraGroupPath.cpp"
#undef main
using Bits=bitset<500>;
struct Order {
 int n;vector<Bits>pred,succ;Bits all;
 explicit Order(int n):n(n),pred(n),succ(n){for(int i=0;i<n;i++)all.set(i);}
 bool read(const string&path){ifstream f(path);int nn;I x,y;if(!(f>>nn>>x>>y)||nn!=n)return false;string s;for(int i=0;i<4*n+2*n*n;i++)if(!(f>>s))return false;int m;if(!(f>>m)||m<0)return false;for(int e=0;e<m;e++){int i,j;if(!(f>>i>>j)||i<1||i>n||j<1||j>n)return false;pred[j-1].set(i-1);}finish();return true;}
 void finish(){for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(pred[i][k])pred[i]|=pred[k];for(int i=0;i<n;i++){if(pred[i][i])throw logic_error("cycle");for(size_t j=pred[i]._Find_first();j<(size_t)n;j=pred[i]._Find_next(j))succ[j].set(i);}}
 Bits close(Bits b,const vector<Bits>&p)const{Bits x=b;for(size_t i=b._Find_first();i<(size_t)n;i=b._Find_next(i))x|=p[i];return x;}
};
struct RoundStats {long long cost=0,repeat=0,cover=0,order=0,cardinality=0;bool infeas=false;U minval=CINF;size_t edges=0;};
// Exact cheapest source-sink path in current corridor, clipped to cap. Remove unsupported
// edges by shortest forward+backward costs. No original low-cost true route removed.
U costPrune(Corridor&co,RoundStats&r){int n=co.n;vector<U>F(n*n,CINF),B(n*n,CINF);U opt=CINF;auto plus=[&](U a,U b){return a==CINF||b==CINF||uint64_t(a)+b>co.cap?CINF:U(a+b);};
 for(int t=0;t<n;t++)for(auto e:co.edges[t]){U v=t==0?e.w:plus(F[(t-1)*n+e.from],e.w);if(v<=co.cap)F[t*n+e.to]=min(F[t*n+e.to],v);}
 for(auto e:co.edges[n]){B[(n-1)*n+e.from]=min(B[(n-1)*n+e.from],e.w);opt=min(opt,plus(F[(n-1)*n+e.from],e.w));}
 if(opt==CINF)return opt;
 for(int t=n-1;t>=1;t--)for(auto e:co.edges[t]){U v=plus(e.w,B[t*n+e.to]);B[(t-1)*n+e.from]=min(B[(t-1)*n+e.from],v);}
 size_t total=0;for(int t=0;t<=n;t++){auto &es=co.edges[t];size_t wr=0;for(auto e:es){U f=t==0?0:F[(t-1)*n+e.from],b=t==n?0:B[t*n+e.to];if(plus(plus(f,e.w),b)!=CINF)es[wr++]=e;else r.cost++;}es.resize(wr);total+=wr;}co.E=total;return opt;
}
// Conditional implication: every source-prefix/sink-suffix through an edge has task sets
// bounded by the per-state intersections/union. In a distinct complete permutation,
// forced tasks (Must or impossible on the other side) have predecessor/successor closure.
// Necessary side partition tests can discard the edge, even with arbitrary costs/context.
RoundStats oneRound(Corridor&co,const Order&ord){RoundStats r;r.minval=costPrune(co,r);if(r.minval==CINF){r.infeas=true;return r;}int n=co.n,N=n*n;
 vector<Bits>mayP(N),mustP(N),mayS(N),mustS(N);vector<uint8_t>sp(N),ss(N);
 for(int t=0;t<n;t++)for(auto e:co.edges[t]){int v=t*n+e.to;Bits m,M;if(t){int u=(t-1)*n+e.from;if(!sp[u])continue;m=mayP[u];M=mustP[u];}m.set(e.to);M.set(e.to);mayP[v]|=m;if(!sp[v])mustP[v]=M;else mustP[v]&=M;sp[v]=1;}
 for(int t=n;t>=1;t--)for(auto e:co.edges[t]){int u=(t-1)*n+e.from;Bits m,M;if(t<n){int v=t*n+e.to;if(!ss[v])continue;m=mayS[v];M=mustS[v];}m.set(e.from);M.set(e.from);mayS[u]|=m;if(!ss[u])mustS[u]=M;else mustS[u]&=M;ss[u]=1;}
 // Precompute closures for mandatory and absent-on-other-side task sets. Only
 // reachable states allocate meaningful entries. All bits refer to actual tasks.
 vector<Bits>reqP(N),reqS(N),missingP(N),missingS(N);for(int u=0;u<N;u++)if(sp[u]&&ss[u]){reqP[u]=ord.close(mustP[u],ord.pred);reqS[u]=ord.close(mustS[u],ord.succ);missingP[u]=ord.close(ord.all&~mayP[u],ord.succ);missingS[u]=ord.close(ord.all&~mayS[u],ord.pred);}
 // Empty prefix/suffix at virtual source/sink. All tasks must lie on other side.
 Bits empty;size_t total=0;
 for(int t=0;t<=n;t++){auto &es=co.edges[t];size_t wr=0;for(auto e:es){int u=t?(t-1)*n+e.from:0,v=t<n?t*n+e.to:0;
  const Bits &mp=t?mayP[u]:empty,&ms=t<n?mayS[v]:empty,&fp=t?mustP[u]:empty,&fs=t<n?mustS[v]:empty;
  if((fp&fs).any()){r.repeat++;continue;}if((mp|ms)!=ord.all){r.cover++;continue;}
  Bits A=(t?reqP[u]:empty)|(t<n?missingS[v]:ord.all),B=(t<n?reqS[v]:empty)|(t?missingP[u]:ord.all);
  if((A&B).any()||(A&~mp).any()||(B&~ms).any()){r.order++;continue;}
  if(A.count()>(size_t)t||B.count()>(size_t)(n-t)||mp.count()<(size_t)t||ms.count()<(size_t)(n-t)){r.cardinality++;continue;}
  es[wr++]=e;
 }es.resize(wr);total+=wr;}co.E=total;r.edges=total;if(!total)r.infeas=true;return r;
}
// Exact single-task conditional support (count 0/1), then project *domains*, not
// prices. Every edge must occur in some cap-feasible path visiting x exactly once.
// Does not claim simultaneous consistency of the independent task supports.
U singletonSupport(Corridor&co,int x){int n=co.n;vector<array<U,2>>F(n*n,{CINF,CINF}),B(n*n,{CINF,CINF});auto plus=[&](U a,U b){return a==CINF||b==CINF||uint64_t(a)+b>co.cap?CINF:U(a+b);};
 for(int t=0;t<n;t++)for(auto e:co.edges[t]){int v=t*n+e.to,g=e.to==x;if(t==0){F[v][g]=min(F[v][g],e.w);continue;}int u=(t-1)*n+e.from;for(int h=0;h+g<=1;h++)F[v][h+g]=min(F[v][h+g],plus(F[u][h],e.w));}
 U opt=CINF;for(auto e:co.edges[n]){int u=(n-1)*n+e.from;B[u][e.from==x]=min(B[u][e.from==x],e.w);opt=min(opt,plus(F[u][1],e.w));}if(opt==CINF)return opt;
 for(int t=n-1;t>=1;t--)for(auto e:co.edges[t]){int u=(t-1)*n+e.from,v=t*n+e.to,g=e.from==x;for(int h=0;h+g<=1;h++)B[u][h+g]=min(B[u][h+g],plus(e.w,B[v][h]));}
 size_t total=0;for(int t=0;t<=n;t++){auto&es=co.edges[t];size_t wr=0;for(auto e:es){int u=t?(t-1)*n+e.from:0,v=t<n?t*n+e.to:0;bool ok=false;for(int h=0;h<2;h++){U f=t?F[u][h]:(h==0?0:CINF),b=t<n?B[v][1-h]:(h==1?0:CINF);ok|=plus(plus(f,e.w),b)!=CINF;}if(ok)es[wr++]=e;}es.resize(wr);total+=wr;}co.E=total;return opt;
}
#ifndef GROUP_SUPPORT_NOMAIN
int main(int argc,char**argv){if(argc<3)return 2;Input in;if(!in.read(argv[1]))return 3;Order ord(in.n);if(string(argv[2])!="-"&&!ord.read(argv[2]))return 4;int rounds=argc>4?stoi(argv[4]):4;int singleton=argc>5?stoi(argv[5]):0;I add=argc>3?stoll(argv[3]):1000000;auto start=chrono::steady_clock::now();auto sec=[&](){return chrono::duration<double>(chrono::steady_clock::now()-start).count();};Layer lay(in);I b=max(bottleneck(lay.node,in.n),bottleneck(lay.arc,in.n+1)),w=in.cost(in.witness);if(b> w)throw logic_error("bad witness/bottleneck");I T=min(w,b+add);Corridor co(lay,T,4000000);cout<<"n "<<in.n<<" base "<<lay.base<<" bottleneck "<<b<<" target "<<T<<" witness "<<w<<" edges "<<co.E<<" dense "<<co.tooDense<<" sec "<<sec()<<endl;if(co.tooDense)return 0;
 I lb=b;for(int z=0;z<rounds;z++){size_t before=co.E;auto r=oneRound(co,ord);if(r.infeas){lb=max(lb,T+1);if(lb>w)throw logic_error("certificate violates witness");cout<<"round "<<z<<" infeasible 1 cost "<<r.cost<<" repeat "<<r.repeat<<" cover "<<r.cover<<" precedence "<<r.order<<" cardinality "<<r.cardinality<<" edges "<<co.E<<" lb "<<lb<<" sec "<<sec()<<endl;break;}
  lb=max(lb,co.offset+r.minval);cout<<"round "<<z<<" infeasible 0 cost "<<r.cost<<" repeat "<<r.repeat<<" cover "<<r.cover<<" precedence "<<r.order<<" cardinality "<<r.cardinality<<" edges "<<co.E<<" lb "<<lb<<" sec "<<sec()<<endl;if(before==co.E)break;
 }
 // Lazy supported-task selection: among currently missing tasks, choose the
 // one with the fewest available ranks; each task tested at most once.
 vector<uint8_t>used(in.n);for(int z=0;z<singleton&&lb<=T;z++){auto p=co.path();if(p.first==CINF){lb=max(lb,T+1);break;}vector<int>count(in.n),support(in.n);for(int i:p.second)count[i]++;vector<uint8_t>seen(in.n);for(int t=0;t<in.n;t++){fill(seen.begin(),seen.end(),0);for(auto e:co.edges[t])seen[e.to]=1;for(int i=0;i<in.n;i++)support[i]+=seen[i];}int pick=-1;for(int i=0;i<in.n;i++)if(!used[i]&&count[i]==0&&(pick<0||support[i]<support[pick]))pick=i;if(pick<0)break;used[pick]=1;size_t before=co.E;U zval=singletonSupport(co,pick);if(zval==CINF)lb=max(lb,T+1);else lb=max(lb,co.offset+zval);cout<<"singleton "<<z<<" task "<<pick<<" support "<<support[pick]<<" edges_before "<<before<<" edges_after "<<co.E<<" lb "<<lb<<" sec "<<sec()<<endl;if(lb>w)throw logic_error("singleton violates witness");}
 cout<<"final "<<lb<<" sec "<<sec()<<endl;return 0;
}
#endif
