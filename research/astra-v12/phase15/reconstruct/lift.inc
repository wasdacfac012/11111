string cert;L bestDrop=-1;
struct DualTransition{int h,e;L c;};
struct Endpoint{int i,j,e;L r;};
using Edges=vector<Endpoint>;
// For an adjacent pair h->i and i->j, every other task k is on the
// same side of both. Sum their unavoidable regret from choosing one side.
L joint(const Endpoint& x0,const Endpoint& x1){
  int h=x0.i,i=x1.i,j=x1.j;
  if(h==j)return inf;
  if(i==n)return 0; // split across virtual end
  if(h!=n&&j!=n&&(must[h][j]||max({Lo[h],Lo[i]-1,Lo[j]-2})>min({Hi[h],Hi[i]-1,Hi[j]-2})))return inf;
  auto &e=out[h][x0.e];auto&f=out[i][x1.e];
  Msk yes=e.before|f.before,no=~(e.free|e.before)|~(f.free|f.before);
  yes.reset(h);no.reset(h);yes.reset(i);no.reset(i);yes.reset(j);no.reset(j);
  if((yes&no).any())return inf;
  L s=0;
  if(j!=n){
    if(e.before[j])return inf;
    if(e.free[j])s+=max(0LL,-(A[h][j]+B[i][j]));
  }
  if(h!=n){
    if(f.free[h])s+=max(0LL,A[i][h]+B[j][h]);
    else if(!f.before[h])return inf;
  }
  Msk both=e.free&f.free;
  for(int k=both._Find_first();k<n;k=both._Find_next(k)){
    L a=A[h][k]+B[i][k],b=A[i][k]+B[j][k];
    s+=min(0LL,a+b)-min(0LL,a)-min(0LL,b);
  }
  Msk one=(e.free&~f.free)|(f.free&~e.free);
  one.reset(h);one.reset(i);one.reset(j);
  for(int k=one._Find_first();k<n;k=one._Find_next(k)){
    L a=e.free[k]?A[h][k]+B[i][k]:A[i][k]+B[j][k];
    s+=yes[k]?max(0LL,a):max(0LL,-a);
  }
  assert(s>=0);return s;
}
L improve(Match&m,L cutoff){
  const L radius=cutoff/4,unseen=cutoff-2*radius;
  Edges low;
  vector<int> row[Max],col[Max];
  for(int i=0;i<=n;i++){
    int t=0;
    for(auto&e:out[i]){
      int j=e.j;L r=-m.w[i][j]-m.u[i]-m.v[j];assert(r>=0);
      if(r<cutoff){
        int k=low.size();low.push_back({i,j,t,r});row[i].push_back(k);col[j].push_back(k);
      }++t;
    }
  }
  vector<vector<DualTransition>> all(n+1);
  L transitions=0;
  for(int i=0;i<=n;i++){
     for(int h:col[i])for(int e:row[i]){
       L inc=low[h].r+low[e].r;
       if(inc>=cutoff)continue;
       inc+=joint(low[h],low[e]);
       if(inc<cutoff){
         if(++transitions>1800000)return 0;
         all[i].push_back({h,e,inc});
       }
     }
  }
  VL shift(low.size());
  auto eval=[&](){
    L s=0;
    for(int i=0;i<=n;i++){
      L a=unseen;
      for(auto t:all[i])a=min(a,t.c+shift[t.h]-shift[t.e]);
      s+=a;
    }
    return s;
  };
  L init=eval(),top=init;
  for(int it=0;it<20;it++){
    int changes=0;
    for(int z=0;z<(int)low.size();z++){
       int x=it%2?low.size()-1-z:z;
       L a=inf,b=inf,ca=unseen,cb=unseen;
       for(auto t:all[low[x].i]){
         L y=t.c+shift[t.h]-shift[t.e];
         if(t.e==x)a=min(a,y);else ca=min(ca,y);
       }
       for(auto t:all[low[x].j]){
         L y=t.c+shift[t.h]-shift[t.e];
         if(t.h==x)b=min(b,y);else cb=min(cb,y);
       }
       L update=clamp(shift[x]+(a-ca+cb-b)/2,-radius,radius);
       changes+=update!=shift[x];shift[x]=update;
    }
    L s=eval();assert(s>=top);top=s;
    if(!changes)break;
  }
  cerr<<"lift "<<cutoff<<" edges "<<low.size()<<" transitions "<<transitions<<" initial "<<init<<" final "<<top<<" "<<sec()<<"\n";
  if(!cert.empty()&&top/2>bestDrop){
      bestDrop=top/2;ofstream f(cert);if(!f)throw runtime_error("no certificate");
      f<<n<<" "<<H<<" "<<mu<<" "<<cutoff<<" "<<base<<" "<<m.score<<" "<<top<<" "<<pairs.size()<<" "<<low.size()<<"\n";
      for(auto z:pairs)f<<z.i<<" "<<z.k<<" "<<A[z.i][z.k]<<" "<<B[z.i][z.k]<<" "<<-A[z.k][z.i]<<" "<<-B[z.k][z.i]<<"\n";
      for(int i=0;i<=n;i++)f<<m.u[i]<<" "<<m.v[i]<<" "<<m.mate[i]<<"\n";
      for(size_t i=0;i<low.size();i++)f<<low[i].i<<" "<<low[i].j<<" "<<shift[i]<<"\n";
   }
   return top/2;
}
