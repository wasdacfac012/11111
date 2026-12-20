from pathlib import Path
s=Path('never.cpp').read_text()
s=s.replace('struct Gate {',r'''
struct Dinic {
 struct Edge{int to;double c;};
 vector<Edge> e;
 vector<vector<int>>g;
 vector<int>level,cur;
 Dinic(int k):g(k),level(k),cur(k){}
 void add(int i,int j,double c){
    if(i==j||c<=1e-10)return;
    g[i].push_back(e.size());e.push_back({j,c});
    g[j].push_back(e.size());e.push_back({i,0});
 }
 bool bfs(){
    fill(level.begin(),level.end(),-1);vector<int>q(1,0);level[0]=0;
    for(int p=0;p<int(q.size());p++){
      int u=q[p];for(int id:g[u])if(e[id].c>1e-10&&level[e[id].to]<0){
         level[e[id].to]=level[u]+1;q.push_back(e[id].to);
      }
    }
    return level[1]>=0;
 }
 double dfs(int i,double d){
    if(i==1)return d;
    for(int &p=cur[i];p<int(g[i].size());++p){
       int id=g[i][p];auto&a=e[id];if(a.c<1e-10||level[i]+1!=level[a.to])continue;
       double w=dfs(a.to,min(a.c,d));
       if(w>1e-10){a.c-=w;e[id^1].c+=w;return w;}
    }
    return 0;
 }
 void go(){while(bfs()){fill(cur.begin(),cur.end(),0);while(dfs(0,1e30)>1e-10){}}}
};
struct Gate {''')
s=s.replace(' Mask late;',' Mask late,early;').replace('if(j!=a.u&&!now[j])','if(!a.early[j]&&!now[j])')
s=s.replace('Gate g;g.u=u;g.late=succs[u];g.late.set(u);g.T.resize(n);','Gate g;g.u=u;g.late=succs[u];g.late.set(u);g.early=preds[u];g.early.set(u);g.T.resize(n);')
s=s.replace('if(!g.late[i]&&P[t-1][i]>1e-6)', 'if(!g.late[i]&&!g.early[i]&&P[t-1][i]>1e-5)')
s=s.replace('if(e.j==u||nxt[e.j])','if(g.early[e.j]||nxt[e.j])')
s=s.replace('          auto &old=g.T[t-1],&now=g.T[t];',r'''       }
       static int num[Max][Max];int nodes=2;
       for(int t=1;t<n;t++)for(auto i=g.T[t]._Find_first();i<Max;i=g.T[t]._Find_next(i))num[t][i]=nodes++;
       if(nodes==2)continue;
       Dinic graph(nodes);
       for(int t=1;t<n;t++){
          auto &old=g.T[t-1],&now=g.T[t];Mask from=old|g.late;
          if(old.none()&&now.none())continue;
          for(auto i=from._Find_first();i<Max;i=from._Find_next(i)){
             int z=old[i]?num[t-1][i]:0;
             double end=0;
             for(int r:positive[t][i]){
                auto&e=pairs[t][r];
                if(now[e.j])graph.add(z,num[t][e.j],e.x);
                else if(z&&!g.early[e.j])end+=e.x;
             }
             if(end>0)graph.add(z,1,end);
          }
       }
       graph.go();
       for(int t=1;t<n;t++)for(auto i=g.T[t]._Find_first();i<Max;i=g.T[t]._Find_next(i))
          if(graph.level[num[t][i]]<0)g.T[t].reset(i);
       for(int t=1;t<n;t++){
          auto &old=g.T[t-1],&now=g.T[t];Mask from=old|g.late;
          if(old.none()&&now.none())continue;''')
s=s.replace('if(e.j!=u&&!now[e.j])','if(!g.early[e.j]&&!now[e.j])')
s=s.replace('memory>9000000||gates.size()>=1350','memory>12500000||gates.size()>=3900')
s=s.replace('for(double t:{.024,.009,.004,.0025,.0017,.0012,.0008})','for(double t:{.024,.009,.005,.004,.003,.0025,.002,.0017,.0015,.0012,.001,.0008,.0007,.0006,.0005,.0004})')
s=s.replace('if(turns>0&&turns<6&&sec()<end)f->noreturn(.98-.065*turns);','if(turns>0&&turns<15&&sec()<end)f->noreturn(.39+.067*(turns%6));')
s=s.replace('if(gap<.002','if(gap<.012')
s=s.replace('x.push_back(.045)','x.push_back(.021)')
Path('returnflow.cpp').write_text(s)
