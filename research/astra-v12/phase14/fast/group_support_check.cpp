#define GROUP_SUPPORT_NOMAIN
#include "group_support.cpp"
int main(){mt19937 rng(20261230);long long legal=0,checks=0,cert=0,deleted=0,repeat=0,cover=0,order=0,card=0,cost=0,nontrivial=0,singCert=0,singDelete=0;
 // Explicit fixture: two zero-cost alternating cycles, both AP supports exist,
 // but every zero layer path repeats two tasks. A cost-five bridge permits a real tour.
 {Input in;in.n=4;in.A.assign(25,FORB);in.D.assign(16,FORB);in.witness={0,1,2,3};auto a=[&](int i,int j,I w){in.A[i*5+j]=w;};a(4,0,0);a(4,2,0);a(0,1,0);a(1,0,0);a(2,3,0);a(3,2,0);a(1,4,0);a(3,4,0);a(1,2,5);for(int t=0;t<4;t++){in.D[(t%2)*4+t]=0;in.D[(2+t%2)*4+t]=0;}Layer l(in);if(l.base||bottleneck(l.node,4)||bottleneck(l.arc,5))throw logic_error("fixture support");Corridor co(l,0);Order ord(4);auto r=oneRound(co,ord);if(!r.infeas)throw logic_error("fixture not cut");cout<<"fixture_zero_bottleneck_deleted "<<r.repeat+r.cover+r.order+r.cardinality<<" witness_cost "<<in.cost(in.witness)<<"\n";}
 for(int n=2;n<=7;n++)for(int it=0;it<150;it++){
 Input in;in.n=n;in.A.resize((n+1)*(n+1));in.D.resize(n*n);in.witness.resize(n);iota(in.witness.begin(),in.witness.end(),0);shuffle(in.witness.begin(),in.witness.end(),rng);
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)in.A[i*(n+1)+j]=(i==j||rng()%5==0)?FORB:rng()%25;
 for(auto &x:in.D)x=rng()%4==0?FORB:rng()%25;
 int last=n;for(int t=0;t<n;t++){int j=in.witness[t];if(in.A[last*(n+1)+j]==FORB)in.A[last*(n+1)+j]=rng()%25;if(in.D[j*n+t]==FORB)in.D[j*n+t]=rng()%25;last=j;}if(in.A[last*(n+1)+n]==FORB)in.A[last*(n+1)+n]=rng()%25;
 Order ord(n);for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(rng()%5==0)ord.pred[in.witness[j]].set(in.witness[i]);ord.finish();
 vector<pair<vector<int32_t>,I>> routes;vector<int32_t>p(n);iota(p.begin(),p.end(),0);I opt=INF;
 do{I v=in.cost(p);if(v==INF)continue;Bits seen;bool ok=true;for(int j:p){if((ord.pred[j]&~seen).any()){ok=false;break;}seen.set(j);}if(ok){routes.push_back({p,v});opt=min(opt,v);legal++;}}while(next_permutation(p.begin(),p.end()));
 Layer l(in);I b=max(bottleneck(l.node,n),bottleneck(l.arc,n+1));if(b>opt)throw logic_error("fake bottleneck");
 for(I T:{b,opt-1,opt,in.cost(in.witness)})if(T>=l.base){Corridor co(l,T);if(co.tooDense)throw logic_error("small dense");
  for(int z=0;z<6;z++){auto old=co.E;auto x=oneRound(co,ord);repeat+=x.repeat;cover+=x.cover;order+=x.order;card+=x.cardinality;cost+=x.cost;deleted+=old-co.E;
   if(x.infeas){if(opt<=T)throw logic_error("false infeasible");cert++;nontrivial+=T>=b;break;}
   for(auto &q:routes)if(q.second<=T){int prev=n;I sum=0;for(int t=0;t<=n;t++){int j=t==n?n:q.first[t];bool found=false;for(auto e:co.edges[t])if(e.from==prev&&e.to==j){found=true;sum+=e.w;break;}if(!found)throw logic_error("lost legal route");prev=j;}if(sum+co.offset!=q.second||sum>co.cap)throw logic_error("bad cost identity");checks++;}
   int task=rng()%n;size_t before=co.E;auto sp=singletonSupport(co,task);if(sp==CINF){if(opt<=T)throw logic_error("false singleton infeas");singCert++;break;}singDelete+=before-co.E;
   for(auto &q:routes)if(q.second<=T){int prev=n;for(int t=0;t<=n;t++){int j=t==n?n:q.first[t];bool found=false;for(auto e:co.edges[t])if(e.from==prev&&e.to==j){found=true;break;}if(!found)throw logic_error("singleton deleted real edge");prev=j;}checks++;}
   if(old==co.E)break;
  }
 }
 }cout<<"cases 900 distinct_legal "<<legal<<" survivor_checks "<<checks<<" infeasible "<<cert<<" beyond_bottleneck "<<nontrivial<<" deleted "<<deleted<<" cost "<<cost<<" repeat "<<repeat<<" cover "<<cover<<" precedence "<<order<<" cardinality "<<card<<" singleton_cert "<<singCert<<" singleton_deleted "<<singDelete<<" errors 0\n";
}
