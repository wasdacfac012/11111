 vector<vector<int>> members;
 vector<Projection> single,duo;
 vector<int> axis,progress,trail;
 double temperature=0;
 void kernels(int mode){
    vector<int> incoming(n,-1),next(n,-1);
    for(int v:topo){
       vector<char> seen(n);
       auto dfs=[&](auto&& self,int x)->bool{
          for(int y:post[x])if(!seen[y]){
             seen[y]=1;
             if(incoming[y]<0||self(self,incoming[y])){incoming[y]=x;return true;}
          }
          return false;
       };
       dfs(dfs,v);
    }
    for(int i=0;i<n;i++)if(incoming[i]>=0)next[incoming[i]]=i;
    axis.resize(n);
    for(int i:topo)if(incoming[i]<0){
       members.emplace_back();
       for(int j=i;j>=0;j=next[j])axis[j]=members.size()-1,members.back().push_back(j);
    }
    int k=members.size();if(k>20)throw runtime_error("too many chains");
    progress.assign(k,0);temperature=100000./sqrt(n);
    Matrix Q=make(n+1,n+1);
    for(int i=0;i<=n;i++){
       double total=0;
       for(int j=0;j<n;j++)if(a.cost[i][j]<certmatch::inf){
          double gap=.001*(a.cost[i][j]-a.u[i]-a.v[j]);
          total+=Q[i][j]=exp(-gap/temperature);
       }
       if(total>0)for(double &z:Q[i])z*=n/((n+1.)*total);
    }
    Matrix G=green(Q);
    for(int i=0;i<k;i++)single.emplace_back(G,members,1<<i);
    if(mode==3||k<=1)return;
    Matrix W=make(k,k);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)W[axis[i]][axis[j]]+=Q[i][j]+Q[j][i];
    trail.push_back(0);int mask=1;
    while(int(trail.size())<k){
        int i=trail.back(),j=-1;
        for(int b=0;b<k;b++)if(!(mask>>b&1)&&(j<0||W[i][b]>W[i][j]))j=b;
        duo.emplace_back(G,members,(1<<i)|(1<<j));
        mask|=1<<j;trail.push_back(j);
    }
 }
 double message(int j,int mode){
    ++progress[axis[j]];
    auto logF=[&](const Projection& p){return double(log(max(1.e-2100L,p.value(j,p.encode(progress)))));};
    double result=0;
    if(mode==3||duo.empty())for(auto &p:single)result+=logF(p);
    else{
       for(auto &p:duo)result+=logF(p);
       for(int a=1;a+1<int(trail.size());a++)result-=logF(single[trail[a]]);
    }
    --progress[axis[j]];
    return result;
 }
