// Conditional three-edge witness local elimination. Unlike group_support,
// preserves optimal true routes only, NOT all feasible low-loss routes.
#define GROUP_SUPPORT_NOMAIN
#include "group_support.cpp"
using Z=__int128_t;
struct Actual{int n;I B=0,Q=0,initial=0;vector<I>o,p,price;vector<int>G,R,Lo,Hi;Order ord;
 explicit Actual(int n):n(n),o(n),p(n),price(n),G((n+1)*(n+1)),R((n+1)*(n+1)),Lo(n),Hi(n,n-1),ord(n){}
 static int scaled(const string&s){size_t k=s.find('.');string a=k==string::npos?s:s.substr(0,k),b=k==string::npos?"":s.substr(k+1);while(b.size()<3)b+='0';if(b.size()!=3)throw logic_error("scaled field");return (a.empty()?0:stoi(a))*1000+stoi(b);}
 bool read(string path){ifstream f(path);int nn;string q;if(!(f>>nn>>initial>>B)||nn!=n)return false;for(int i=0;i<n;i++){if(!(f>>q>>o[i]>>p[i]>>price[i]))return false;Q+=scaled(q);}for(int i=0;i<n;i++)for(int j=0;j<n;j++){if(!(f>>q))return false;G[i*(n+1)+j]=scaled(q);}for(int i=0;i<n;i++)for(int j=0;j<n;j++){if(!(f>>q))return false;R[i*(n+1)+j]=scaled(q);}int m;if(!(f>>m))return false;for(int k=0;k<m;k++){int i,j;if(!(f>>i>>j)||i<1||i>n||j<1||j>n)return false;ord.pred[j-1].set(i-1);}ord.finish();for(int i=0;i<n;i++){if(!(f>>Lo[i]>>Hi[i]))return false;Lo[i]--;Hi[i]--;}return true;}
 I bill(const vector<int32_t>&v)const{I z=0,s=initial;for(int i:v){z+=s*p[i]+o[i]*price[i];s+=o[i];}return z;}
 long double score(const vector<int32_t>&v)const{I g=Q,r=0;int last=n;for(int i:v){g+=G[last*(n+1)+i];r+=R[last*(n+1)+i];last=i;}return g*expl(-static_cast<long double>(bill(v))/B-static_cast<long double>(r)/500000);}
 bool legal(const vector<int32_t>&v)const{if(bill(v)>B)return false;Bits seen;for(int t=0;t<n;t++){int i=v[t];if(t<Lo[i]||t>Hi[i]||(ord.pred[i]&~seen).any())return false;seen.set(i);}return true;}
 // Swap x,y at ranks t-1,t, in known local context a,x,y,b. True feasibility
 // follows from adjacency/incomparability, explicit windows and nonpositive exact fee delta.
 bool dominates(int t,int a,int x,int y,int b)const{if(x==y||ord.pred[x][y]||ord.pred[y][x]||t<Lo[x]||t>Hi[x]||t-1<Lo[y]||t-1>Hi[y])return false;
  I dc=o[y]*p[x]-o[x]*p[y];if(dc>0)return false;auto delta=[&](const vector<int>&m){auto w=[&](int i,int j){return m[i*(n+1)+j];};return I(w(a,y)+w(y,x)+w(x,b))-w(a,x)-w(x,y)-w(y,b);};I dg=delta(G),dr=delta(R);if(Q==0)return dg>0&&dr<=0;
  I den=dg>=0?Q+100000LL*(n-1)+dg:Q+dg;if(den<=0)return false;
  // log(1+z)>=z/(1+z); above denom bounds minimize that lower bound on X∈[Q,Xmax].
  return Z(dg)*500000*B-Z(dr)*den*B-Z(dc)*den*500000>0;
 }
};
struct SwapStats {I removed=0,eligible=0,contexts=0,dominated=0,incompatible=0,geometry=0;};
// Limited witness family: only if the conditional edge has <=maxContexts
// immediate predecessor/successor pairs. Every route through this edge contains
// one such pair. Reject if all *cap-feasible* pairs are impossible or strictly
// dominated. Uses exact forward/backward costs, doesn't assume worst full context.
SwapStats swapRound(Corridor&co,const Actual&a,int maxContexts=64){int n=co.n;vector<U>F(n*n,CINF),B(n*n,CINF);auto plus=[&](U x,U y){return x==CINF||y==CINF||uint64_t(x)+y>co.cap?CINF:U(x+y);};
 for(int t=0;t<n;t++)for(auto e:co.edges[t]){U v=t?plus(F[(t-1)*n+e.from],e.w):e.w;F[t*n+e.to]=min(F[t*n+e.to],v);}
 for(auto e:co.edges[n])B[(n-1)*n+e.from]=min(B[(n-1)*n+e.from],e.w);
 for(int t=n-1;t>=1;t--)for(auto e:co.edges[t])B[(t-1)*n+e.from]=min(B[(t-1)*n+e.from],plus(e.w,B[t*n+e.to]));
 SwapStats st; // Compute witnesses from current graph, then delete simultaneously per layer; earlier layer removal safe by induction.
 for(int t=1;t<n;t++){vector<vector<Edge>>left(n),right(n);for(auto e:co.edges[t-1])left[e.to].push_back(e);for(auto e:co.edges[t+1])right[e.from].push_back(e);
  auto &es=co.edges[t];size_t wr=0;for(auto e:es){const auto &L=left[e.from],&R=right[e.to];if(L.size()*R.size()>size_t(maxContexts)){es[wr++]=e;continue;}st.eligible++;bool all=true;for(auto l:L){for(auto r:R){U f=t==1?0:F[(t-2)*n+l.from],b=t==n-1?0:B[(t+1)*n+r.to];U v=plus(plus(plus(plus(f,l.w),e.w),r.w),b);if(v==CINF){st.incompatible++;continue;}int vtx[4]={l.from,e.from,e.to,r.to};bool geo=true;for(int i=0;i<4;i++)if(vtx[i]<n)for(int j=i+1;j<4;j++)if(vtx[j]<n&&(vtx[i]==vtx[j]||a.ord.pred[vtx[i]][vtx[j]]))geo=false;
 if(!geo){st.geometry++;continue;}st.contexts++;if(a.dominates(t,l.from,e.from,e.to,r.to))st.dominated++;else{all=false;break;}}if(!all)break;}if(all){st.removed++;}else es[wr++]=e;}co.E-=es.size()-wr;es.resize(wr);
 }return st;
}
#ifndef GROUP_SWAP_NOMAIN
int main(int argc,char**argv){if(argc<3)return 2;Input in;if(!in.read(argv[1]))return 3;Actual a(in.n);if(!a.read(argv[2]))return 4;Layer l(in);I b=max(bottleneck(l.node,in.n),bottleneck(l.arc,in.n+1));I target=min(in.cost(in.witness),b+(argc>3?stoll(argv[3]):1000000));Corridor co(l,target,4000000);cout<<"n "<<in.n<<" target "<<target<<" edges "<<co.E<<" dense "<<co.tooDense<<endl;if(co.tooDense)return 0;for(int k=0;k<3;k++){auto z=swapRound(co,a);cout<<"round "<<k<<" eligible "<<z.eligible<<" contexts "<<z.contexts<<" dominated "<<z.dominated<<" cost_incomp "<<z.incompatible<<" geom_incomp "<<z.geometry<<" removed "<<z.removed<<" edges "<<co.E<<endl;if(!z.removed)break;}cout<<"OPTIMAL_ONLY do not infer all-path bound\n";return 0;}
#endif
