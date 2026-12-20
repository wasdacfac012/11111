from pathlib import Path
s=Path('flatstrong.cpp').read_text()
s=s.replace('struct E {int i,j,cut; double w;};','''struct E {int i,j,cut; double w,x; int id;};
using Mask=bitset<Max>;
struct Separator {
 int u,v,s,e,loc;
 vector<Mask> S;
 Mask ok;
 vector<int> payment;
 double value;
};
''')
s=s.replace(' int H,k,dim;',r'''
 int H,k,dim,baseDim,edgeN=0;
 vector<Separator> pieces;
 vector<pair<int,int>> affected[Max];
 VD marked,edgeUse;
 vector<int> idx[Max][Max];
 long long payments=0;
 set<tuple<int,int,int,int>> history;
''')
s=s.replace('cerr<<"variables "','''baseDim=dim;
   for(int t=1;t<n;t++)for(auto&e:pairs[t]){
      idx[t][e.i].push_back(int(&e-&pairs[t][0]));
      e.id=edgeN++;
   }
   marked.assign(edgeN,0.);edgeUse.assign(edgeN,0.);
   cerr<<"variables "''')
s=s.replace(' L verify(const VD&y){',r'''
 inline void adjust(int t,const VD&y,int sign){
   for(auto [m,z]:affected[t]){
      auto &a=pieces[m]; L l=sign*llround(Scale*y[a.loc]*y[a.loc]);
      for(auto i=a.S[z]._Find_first();i<Max;i=a.S[z]._Find_next(i)){
        for(int j:active[t])if(a.ok[j]&&!a.S[z+1][j])w[i][j]+=l;
      }
   }
 }
 // The reachability cut can use any support threshold. Certification always uses all arcs.
 void addcuts(int limit, int d, int stride,double theta,int turn){
    VD g;objective(x,g);
    vector<Separator> all;
    for(int u=0;u<n;u++)for(int v:post[u]){
       Mask ok=~(preds[u]|succs[v]);ok.reset(u);ok.set(v);
       vector<pair<int,int>> targets;
       for(int start=max(0,Lo[v]-d)+turn%stride;start<=min(n-2,Hi[u]);start+=stride){
          int en=min(Hi[v],start+d);
          if(en<=start||history.count({u,v,start,en}))continue;
          double gap=Hstar[en][v]-(start?Hstar[start-1][u]:0.);
          if(gap<=.004)continue;
          Separator a{u,v,start,en,-1,{},ok,{},0};a.S.resize(en-start+1);
          for(int t=start;t<=en;t++){
             if(Lo[u]<=t&&t<=Hi[u])a.S[t-start].set(u);
             if(t==start)continue;
             auto&old=a.S[t-start-1],&now=a.S[t-start];
             for(auto i=old._Find_first();i<Max;i=old._Find_next(i)){
               for(int r:idx[t][i]){
                  auto&e=pairs[t][r];
                  if(e.x>theta&&e.j!=v&&ok[e.j])now.set(e.j);
               }
             }
             for(auto i=old._Find_first();i<Max;i=old._Find_next(i)){
               for(int r:idx[t][i]){
                  auto&e=pairs[t][r];if(ok[e.j]&&!now[e.j])gap-=e.x;
               }
             }
             if(gap<=.004)break;
          }
          if(gap>.004){a.value=gap;all.push_back(move(a));}
       }
    }
    sort(all.begin(),all.end(),[](auto&a,auto&b){return a.value>b.value;});
    long long old=payments;int entered=0;
    for(auto&a:all){
       if(entered>=limit||payments>7500000)break;
       for(int t=a.s+1;t<=a.e;t++){
          auto &old=a.S[t-a.s-1],&now=a.S[t-a.s];
          for(auto i=old._Find_first();i<Max;i=old._Find_next(i)){
             for(int r:idx[t][i]){
                auto&e=pairs[t][r];if(a.ok[e.j]&&!now[e.j])a.payment.push_back(e.id);
             }
          }
          affected[t].push_back({int(pieces.size()),t-a.s-1});
       }
       a.loc=dim++;x.push_back(.10);payments+=a.payment.size();++entered;
       history.insert({a.u,a.v,a.s,a.e});
       pieces.push_back(move(a));
    }
    cerr<<"cuts "<<entered<<" of "<<all.size()<<" payments "<<payments-old<<" gap "<<(all.empty()?0:all[0].value)<<" t "<<sec()<<'\n';
 }
 L verify(const VD&y){''')
s=s.replace('    L total=base;',r'''    for(auto&a:pieces){
       L l=price(y[a.loc]*y[a.loc]);
       if(a.s)(*p)[a.s-1][a.u]+=l;(*p)[a.e][a.v]-=l;
    }
    L total=base;''')
s=s.replace('       for(int j:active[t])b0[j]=Best{};','''       adjust(t,y,1);
       for(int j:active[t])b0[j]=Best{};''')
s=s.replace('       for(int j:active[t])a[j]=b0[j];','''       for(int j:active[t])a[j]=b0[j];
       adjust(t,y,-1);''')
s=s.replace('    for(int i=0;i<n;i++)b[n-1][i]-=y[i];',r'''    for(auto&a:pieces){
        double d=y[a.loc]*y[a.loc];
        if(a.s)b[a.s-1][a.u]+=d;b[a.e][a.v]-=d;
        for(int id:a.payment)marked[id]+=d;
    }
    for(int i=0;i<n;i++)b[n-1][i]-=y[i];''')
s=s.replace('               if(e.cut)e.w=q[e.i][e.j]*exp(min(110.,y[e.cut]*y[e.cut]/tempo));',r'''               double d=marked[e.id];marked[e.id]=0;
               if(e.cut)d+=y[e.cut]*y[e.cut];
               e.w=q[e.i][e.j]*(d==0?1:exp(min(110.,d/tempo)));''')
s=s.replace('for(const auto&e:pairs[t]){','for(auto&e:pairs[t]){')
s=s.replace('           if(e.cut)gr[e.cut]',r'''           edgeUse[e.id]=e.x=u*F[t-1][e.i];
           if(e.cut)gr[e.cut]''')
s=s.replace('    return ans;',r'''    for(auto&a:pieces){
       double d=(a.s?Hstar[a.s-1][a.u]:0.)-Hstar[a.e][a.v];
       for(int id:a.payment)d+=edgeUse[id];
       gr[a.loc]=2*y[a.loc]*d;
    }
    return ans;''')
s=s.replace('for(double t:{.043,.015,.006,.0025})if(sec()<end)f->fit(it,t,end);',r'''int turns=0;
   int span=argc>6?atoi(argv[6]):12;
   for(double t:{.024,.009,.004,.0025,.0017,.0012,.0008})if(sec()<end){
      f->fit(it,t,end);
      if(turns>0&&span>0&&sec()<end)f->addcuts(500,span,7,t*.6,turns);
      turns++;
   }''')
Path('rankcut.cpp').write_text(s)
a=Path('flatlog.cpp').read_text()
s=s[:s.index(' void prepare(double t)')]+a[a.index(' void prepare(double t)'):a.index(' double objective')]+s[s.index(' double objective'):]
s=s[:s.index('        if(!t)')]+a[a.index('        fill_n(z,n,-1.e40);'):a.index('       for(const auto&e:pairs[t])z[e.i]')]+s[s.index('       for(auto&e:pairs[t]){\n           double u=e.w*r[e.j]'):]
s=s.replace('               e.p=f[e.i]+e.w;z[e.j]=max(z[e.j],e.p);','''               double d=marked[e.id];marked[e.id]=0.;
               if(e.cut)d+=y[e.cut]*y[e.cut];
               e.x=f[e.i]+e.w+d;z[e.j]=max(z[e.j],e.x);''')
s=s.replace('u=(e.p-z','u=(e.x-z').replace('e.p=(u>=','e.x=(u>=')
s=s.replace('double u=e.w*r[e.j];z[e.i]+=u;','double u=e.x*r[e.j];z[e.i]+=u;')
s=s.replace('edgeUse[e.id]=e.x=u*F[t-1][e.i];','edgeUse[e.id]=e.x=u;').replace('*u*F[t-1][e.i];','*u;').replace('       for(int i:active[t-1])z[i]*=F[t-1][i];','')
s=s.replace('x.push_back(.10)','x.push_back(.036)').replace('if(turns>0&&span>0&&sec()<end)','if(turns>0&&turns<6&&span>0&&sec()<end)')
Path('rankcutlog.cpp').write_text(s)
