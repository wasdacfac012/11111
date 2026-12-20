from pathlib import Path
s=Path('rankcutlog.cpp').read_text()
s=s.replace('struct Flow {',r'''
struct Gate {
  int u,loc;
  Mask late;
  vector<Mask> T;
  vector<int> positive,negative;
};
struct Flow {
 vector<Gate> gates;
 vector<int> maypay[Max];
 long long memory=0;
''')
s=s.replace('   for(auto [m,z]:affected[t]){',r'''
   for(int idx:maypay[t]){
     auto &a=gates[idx];
     L l=sign*llround(Scale*y[a.loc]*y[a.loc]);
     auto&old=a.T[t-1];auto&now=a.T[t];
     for(auto i=old._Find_first();i<Max;i=old._Find_next(i)){
        for(int j:active[t])if(j!=a.u&&!now[j])w[i][j]+=l;
     }
     for(auto i=a.late._Find_first();i<Max;i=a.late._Find_next(i)){
        for(auto j=now._Find_first();j<Max;j=now._Find_next(j))w[i][j]-=l;
     }
   }
   for(auto [m,z]:affected[t]){''')
s=s.replace(' L verify(const VD&y){',r'''
 void noreturn(double frac){
    VD g;objective(x,g);
    vector<vector<vector<int>>> positive(n,vector<vector<int>>(n));
    for(int t=1;t<n;t++)for(auto&e:pairs[t])if(e.x>2e-7)positive[t][e.i].push_back(int(&e-&pairs[t][0]));
    int kept=0;double worst=0;long long inc=0;
    for(int u=0;u<n;u++){
       Gate g;g.u=u;g.late=succs[u];g.late.set(u);g.T.resize(n);
       for(int t=Hi[u];t>0;t--){
           auto&nxt=g.T[t];auto&cur=g.T[t-1];
           for(int i:active[t-1])if(!g.late[i]&&P[t-1][i]>1e-6){
              double d=0;
              for(int r:positive[t][i]){
                 auto&e=pairs[t][r];if(e.j==u||nxt[e.j])d+=e.x;
              }
              if(d>frac*P[t-1][i])cur.set(i);
           }
       }
       // Keep only reachable states in the negative part of the cut.
       double gap=0;
       g.T[0].reset();
       for(int t=1;t<n;t++){
          Mask from=g.T[t-1]|g.late;if(g.T[t].none()&&g.T[t-1].none())continue;
          Mask reach;
          for(auto i=from._Find_first();i<Max;i=from._Find_next(i)){
             for(int r:positive[t][i])reach.set(pairs[t][r].j);
          }
          g.T[t]&=reach;
          auto &old=g.T[t-1],&now=g.T[t];
          for(auto i=from._Find_first();i<Max;i=from._Find_next(i)){
            bool back=old[i];
            for(int r:idx[t][i]){
              auto&e=pairs[t][r];
              if(back){
                 if(e.j!=u&&!now[e.j]){gap-=e.x;g.positive.push_back(e.id);}
              }else if(now[e.j]){gap+=e.x;g.negative.push_back(e.id);}
            }
          }
       }
       if(gap<.002||memory>9000000||gates.size()>=1350)continue;
       inc+=g.negative.size()+g.positive.size();memory+=g.negative.size()+g.positive.size();
       for(int t=1;t<n;t++)if(g.T[t].any()||g.T[t-1].any())maypay[t].push_back(int(gates.size()));
       g.loc=dim++;x.push_back(.045);worst=max(worst,gap);++kept;gates.push_back(move(g));
    }
    cerr<<"noreturn "<<kept<<" gap "<<worst<<" incidence "<<inc<<" elapsed "<<sec()<<'\n';
 }
 L verify(const VD&y){''')
s=s.replace('    for(auto&a:pieces){\n        double d=y[a.loc]*y[a.loc];',r'''    for(auto&a:gates){
        double d=y[a.loc]*y[a.loc];
        for(int id:a.positive)marked[id]+=d;
        for(int id:a.negative)marked[id]-=d;
    }
    for(auto&a:pieces){
        double d=y[a.loc]*y[a.loc];''')
s=s.replace('    return ans;',r'''    for(auto&a:gates){
        double d=0;
        for(int id:a.positive)d+=edgeUse[id];
        for(int id:a.negative)d-=edgeUse[id];
        gr[a.loc]=2*y[a.loc]*d;
    }
    return ans;''')
s=s.replace('      turns++;','''      if(turns>0&&turns<6&&sec()<end)f->noreturn(.98-.065*turns);
      turns++;''')
Path('never.cpp').write_text(s)
