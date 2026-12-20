 // Release/deadline closure and Hall equality for prefix completions.
 Seq enforce(const Seq&priority){
    int due[Max]{},deg[Max]{},rank[Max]{};
    bitset<Max> left;
    Seq result;result.reserve(n);
    for(int i=0;i<n;i++){
       ++due[Hi[i]];deg[i]=pre[i].size();rank[priority[i]]=i;left.set(i);
    }
    int last=n;
    for(int t=0;t<n;t++){
       int cutoff=n-1;
       for(int u=t,k=0;u<n;u++)if((k+=due[u])>=u-t+1){cutoff=u;break;}
       int use=-1;
       if(last<n&&rank[last]+1<n){
         int v=priority[rank[last]+1];
         if(left[v]&&!deg[v]&&Lo[v]<=t&&Hi[v]<=cutoff)use=v;
       }
       if(use<0)for(int j:priority)if(left[j]&&!deg[j]&&Lo[j]<=t&&Hi[j]<=cutoff){use=j;break;}
       if(use<0)return {};
       result.push_back(use);left.reset(use);--due[Hi[use]];
       last=use;for(int x:post[use])--deg[x];
    }
    return result;
 }
