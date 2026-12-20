 // The placement assignment prices a lower envelope of Smith debt.
 bool joint=false;
 double tau[Max][Max],rho[Max],sigma[Max],prefixPrice[Max],paid=0;
 struct Mark{
    int rank[Max],count[Max]{},m=0;
    I64 balance[Max]{},sum=0,mass[Max];
    void change(int x,int z){
       int i=rank[x];m+=z;I64 v=z*mass[i];sum+=v;
       for(;i<=n;i+=i&-i){count[i]+=z;balance[i]+=v;}
    }
    I64 least(int need)const{
       int i=0;I64 h=0;
       for(int w=256;w;w/=2){
          int j=i+w;
          if(j<=n&&count[j]<=need){need-=count[j];h+=balance[j];i=j;}
       }
       return h;
    }
 };
 void slots(){
    potential.build();
    Seq order(n);iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[](int a,int b){return job[a].tok<job[b].tok;});
    Seq open[Max],close[Max];
    for(int i=0;i<n;i++){open[Lo[i]].push_back(i);close[Hi[i]+1].push_back(i);}
    for(int x=0;x<n;x++){
       Mark b;
       for(int i=0;i<n;i++){b.rank[order[i]]=i+1;b.mass[i+1]=job[order[i]].tok;}
       int seen=0;I64 forced=0;Mask can;
       for(int y=0;y<n;y++)if(x!=y){
          if(preds[x][y]){++seen;forced+=job[y].tok;}
          else if(!succs[x][y])can.set(y);
       }
       for(int t=0;t<n;t++){
          for(int y:open[t])if(can[y])b.change(y,1);
          for(int y:close[t])if(can[y]){b.change(y,-1);++seen;forced+=job[y].tok;}
          int k=t-seen;tau[x][t]=1e40;
          if(t<Lo[x]||t>Hi[x]||k<0||k>b.m)continue;
          I64 lo=forced+b.least(k),hi=forced+b.sum-b.least(b.m-k);
          I64 pos=clamp(potential.coordinate[x],lo,hi);
          tau[x][t]=max(0.,unit(x,pos));
       }
    }
    fill_n(rho,n,0);fill_n(sigma,n,0);
    double d[Max];int mate[Max],via[Max];fill_n(mate,n,-1);
    for(int x=0;x<n;x++){
       mate[n]=x;int t=n;Mask done;
       fill_n(d,n,1e60);
       do{
          int i=mate[t],j=-1;double step=1e50;
          for(int y=0;y<n;y++)if(!done[y]){
             double c=tau[i][y]-rho[i]-sigma[y];
             if(c<d[y]){d[y]=c;via[y]=t;}
             if(d[y]<step||(d[y]==step&&mate[y]==-1)){step=d[y];j=y;}
          }
          assert(j>=0&&step<1e35);
          rho[x]+=step;
          for(int y=0;y<n;y++)if(done[y])rho[mate[y]]+=step,sigma[y]-=step;else d[y]-=step;
          t=j;done[t]=1;
       }while(mate[t]>=0);
       while(t<n){mate[t]=mate[via[t]];t=via[t];}
    }
    prefixPrice[0]=0;paid=0;
    for(int i=0;i<n;i++){prefixPrice[i+1]=prefixPrice[i]+sigma[i];paid+=rho[i]+sigma[i];}
 }
 double jointCharge(int i,int j)const{
    if(i==n)return max(0.,.5*(unit(j,0)-rho[j]-sigma[0]));
    if(j==n)return max(0.,.5*(unit(i,potential.total-job[i].tok)-rho[i]-sigma[n-1]));
    double best=1e80,high=-1e80;
    for(int t=max(Lo[i],Lo[j]-1);t<=min(Hi[i],Hi[j]-1);t++){
       if(tau[i][t]>1e35||tau[j][t+1]>1e35)continue;
       double credit=rho[i]+rho[j]+sigma[t]+sigma[t+1];
       best=min(best,tau[i][t]+tau[j][t+1]-credit);high=max(high,credit);
    }
    if(high<-1e70)return 0;
    return max({0.,.5*best,prepay(i,j)-.5*high});
 }
