from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'rank.cpp').read_text()
def sub(a,b,c):
 global s
 t=s.index(a);v=s.index(b,t);s=s[:t]+c+s[v:]
s=s.replace('int offset;', '''int offset,extra;
struct Positioned {int i,j,l,r,off;};
vector<Positioned> relations;
double pa[Max][Max],pgrad[Max][Max],prefactor=.01;
L exactpa[Max][Max];''')
s=s.replace('offset=hh(n,0);dim=offset+4*pairs.size();','''offset=hh(n,0);extra=dim=offset+4*pairs.size();
  for(int i=0;i<n;i++)for(int j:post[i]){
    int l=Lo[j]+1,r=Hi[i]+1;
    if(l>r)continue;
    relations.push_back({i,j,l,r,dim-l});dim+=r-l+1;
  }''')
s=s.replace('  vector<L>y(offset);','''  memset(exactpa,0,sizeof(exactpa));
  for(auto e:relations){
    L v=0;
    for(int t=0;t<n;t++){
       if(e.l<=t&&t<=e.r){
         double a=x[e.off+t];if(!(abs(a)<100))throw overflow_error("rel");
         v+=llround(prefactor*Scale*a*a);
       }
       exactpa[e.j][t]+=v;
       if(t>0)exactpa[e.i][t-1]-=v;
    }
  }
  vector<L>y(offset);''')
s=s.replace('w+(i<n?y[hh(i,t)]+y[uu(t)]','w+(i<n?y[hh(i,t)]+y[uu(t)]+exactpa[i][t]')
sub('void select(', 'struct FreeVar', '''void select(Match&m,int K){
 vector<tuple<L,int,int>> cols[Max];
 for(int i=0;i<=n;i++){
   vector<pair<L,int>> best;
   int z=0;
   for(auto&e:out[i]){
     int j=e.j;L r=-m.u[i]-m.v[j]-m.w[i][j];
     best.emplace_back(r,z);cols[j].emplace_back(r,i,z);
     if(i==n||j==n||r==0)bag[i].push_back(z);
     z++;
   }
   sort(best.begin(),best.end());
   for(int t=0;t<(int)best.size()&&t<K;t++)bag[i].push_back(best[t].second);
   x[i]=m.v[i]/Scale;
 }
 for(int j=0;j<=n;j++){
   auto &q=cols[j];sort(q.begin(),q.end());
   for(int t=0;t<(int)q.size()&&t<K;t++)bag[get<1>(q[t])].push_back(get<2>(q[t]));
 }
 int num=0;
 for(int i=0;i<=n;i++){
   auto &q=bag[i];sort(q.begin(),q.end());q.erase(unique(q.begin(),q.end()),q.end());num+=q.size();
 }
 cerr<<"active "<<num<<" ";
}
''')
s=s.replace(' double eps=tau/32.;',''' memset(pa,0,sizeof(pa));memset(pgrad,0,sizeof(pgrad));
 for(auto e:relations){
    double v=0;
    for(int t=0;t<n;t++){
       if(e.l<=t&&t<=e.r){double a=p[e.off+t];v+=prefactor*a*a;}
       pa[e.j][t]+=v;
       if(t>0)pa[e.i][t-1]-=v;
    }
 }
 double eps=tau/32.;''')
s=s.replace('double num=base-cost+rankscale','double num=base-cost+(i<n?pa[i][t]:0.)+rankscale')
s=s.replace('g[uu(t)]+=y;', 'g[uu(t)]+=y;pgrad[i][t]+=r*entry[u][t-e.l];')
s=s.replace('\n z=offset;\n for(auto e:pairs){','''\n z=offset;
 for(auto e:relations){
    double h=0;
    for(int t=n-1;t>=e.l;t--){
       h+=pgrad[e.j][t]-pgrad[e.i][t-1];
       if(t<=e.r)g[e.off+t]=2*prefactor*p[e.off+t]*h;
    }
 }
 for(auto e:pairs){''')
s=s.replace('if(argc>6)rankscale=stod(av[6]);','''if(argc>6)rankscale=stod(av[6]);
 for(int i=extra;i<dim;i++)x[i]=.14;''')
s=s.replace('select(m,4);','select(m,4);').replace('tau*.2','tau*.1').replace('.003,.0006,.00015,.00004','.002,.0006,.00015,.00004')
(here/'rank2.cpp').write_text(s)
