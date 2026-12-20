#define LAST_AP_NOMAIN
#include "group_last_ap.cpp"
int main(){mt19937 rng(20261228);long long apperm=0,forcetest=0,paths=0,classes=0;for(int n=2;n<=7;n++)for(int it=0;it<100;it++){
 Input in;in.n=n;in.A.resize((n+1)*(n+1));in.D.resize(n*n);in.witness.resize(n);iota(in.witness.begin(),in.witness.end(),0);shuffle(in.witness.begin(),in.witness.end(),rng);auto w=in.witness;
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)in.A[i*(n+1)+j]=(i==j||rng()%5==0)?FORB:rng()%25;
 for(auto &x:in.D)x=rng()%4==0?FORB:rng()%25;
 int last=n;for(int t=0;t<n;t++){int j=w[t];if(in.A[last*(n+1)+j]==FORB)in.A[last*(n+1)+j]=rng()%25;if(in.D[j*n+t]==FORB)in.D[j*n+t]=rng()%25;last=j;}if(in.A[last*(n+1)+n]==FORB)in.A[last*(n+1)+n]=rng()%25;
 auto out=lastBounds(in,true);vector<I>minClass(n+1,INF);vector<int32_t>p(n);iota(p.begin(),p.end(),0);do{I v=in.cost(p);if(v==INF)continue;paths++;int t=n;while(t&&p[t-1]==w[t-1])t--;if(t)minClass[t]=min(minClass[t],v);}while(next_permutation(p.begin(),p.end()));
 for(int t=1;t<=n;t++){vector<int>ra={n},col;for(int i=0;i<t;i++){ra.push_back(w[i]);col.push_back(w[i]);}col.push_back(t<n?w[t]:n);sort(col.begin(),col.end());I ar=INF,av=INF,sl=INF;
  do{I v=0;bool okay=true;for(int i=0;i<=t;i++){I z=in.a(ra[i],col[i]);if(z==FORB){okay=false;break;}v+=z;}if(okay){ar=min(ar,v);auto j=find(col.begin(),col.end(),t<n?w[t]:n);int r=j-col.begin();if(r>0&&r<t)av=min(av,v);}apperm++;}while(next_permutation(col.begin(),col.end()));
  vector<int>s(t);iota(s.begin(),s.end(),0);do{I v=0;bool ok=true;for(int i=0;i<t;i++){I z=in.d(w[i],s[i]);if(z==FORB){ok=false;break;}v+=z;}if(ok)sl=min(sl,v);apperm++;}while(next_permutation(s.begin(),s.end()));
  auto b=out[t-1];if(b.arc!=ar||b.slot!=sl||b.avoid!=av||b.lb>minClass[t]){cerr<<"bad n "<<n<<" t "<<t<<" values "<<b.arc<<" "<<ar<<" "<<b.slot<<" "<<sl<<" "<<b.avoid<<" "<<av<<" "<<b.lb<<" "<<minClass[t]<<endl;return 1;}classes++;
 }
 // Independent exact forced-column comparison on all borders of dense/random matrix.
 GrowingMin z(n);for(int i=1;i<=n;i++)for(int j=1;j<=n;j++)z.at(i,j)=i==j?0:(rng()%4?I(rng()%25):INF);
 for(int m=1;m<=n;m++){if(!z.grow()||!z.valid())return 2;auto q=z.forceColumn(m);vector<I>ex(m+1,INF);vector<int>a(m);iota(a.begin(),a.end(),1);do{I v=0;bool ok=true;for(int i=1;i<=m;i++){I x=z.get(i,a[i-1]);if(x==INF){ok=false;break;}v+=x;}if(ok){int row=find(a.begin(),a.end(),m)-a.begin()+1;ex[row]=min(ex[row],v);} }while(next_permutation(a.begin(),a.end()));for(int i=1;i<=m;i++){forcetest++;if(q[i]!=ex[i])return 3;}}
 }cout<<"cases 600 assignment_permutations "<<apperm<<" forced_column_values "<<forcetest<<" distinct_paths "<<paths<<" last_classes "<<classes<<" errors 0\n";}
