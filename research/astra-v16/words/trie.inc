    struct Way{int from,to,i,j;double k;};
    vector<Way> sparse;
    vector<int> letter;
    vector<vector<int>> selected;
    vector<double> prefix;
    alignas(64) double adjustPair[M][M];
    void dictionary(const vector<vector<int>>&words){
       sparse.clear();letter.resize(n);iota(letter.begin(),letter.end(),0);
       map<vector<int>,int> ids;
       for(int i=0;i<n;i++)ids[{i}]=i;
       for(auto &w:words){
          vector<int> p{w[0]};int u=w[0];
          for(int r=1;r+1<(int)w.size();r++){
             int i=w[r-1],j=w[r];p.push_back(j);
             auto [it,newp]=ids.emplace(p,int(ids.size()));
             if(newp){sparse.push_back({u,it->second,i,j,arcK[i][j]});letter.push_back(j);}
             u=it->second;
          }
       }
       for(auto &w:words){
          int j=w.back(),i=w[w.size()-2];
          int u=ids.at(vector<int>(w.begin(),w.end()-1));
          for(int a=1;a<(int)w.size();a++){
             auto it=ids.find(vector<int>(w.begin()+a,w.end()));
             if(it!=ids.end())sparse.push_back({u,it->second,i,j,-arcK[i][j]});
          }
       }
       prefix.resize(n*letter.size());
    }
    void chooseWords(){
       vector<pair<double,vector<int>>> patterns;
       vector<vector<int>> adj(n);
       vector<vector<double>> prob(n,vector<double>(n));
       for(int i=0;i<n;i++){
          double s=0;
          for(int j=0;j<n;j++)if(i!=j&&arcK[i][j]){
             s+=prob[i][j]=arcK[i][j]*exp(price[j]/tau);
             adj[i].push_back(j);
          }
          int take=min(6,(int)adj[i].size());
          partial_sort(adj[i].begin(),adj[i].begin()+take,adj[i].end(),
             [&](int x,int y){return prob[i][x]>prob[i][y];});
          adj[i].resize(take);
          if(s>0)for(double&v:prob[i])v/=s;
       }
       for(int i=0;i<n;i++)for(int j:adj[i]){
          double r=prob[i][j];
          if(r*prob[j][i]>1.e-6)patterns.push_back({r*prob[j][i],{i,j,i}});
          for(int k:adj[j])if(k!=i){
             double u=r*prob[j][k];
             if(u*prob[k][i]>1.e-6)patterns.push_back({u*prob[k][i],{i,j,k,i}});
             for(int l:adj[k])if(l!=i&&l!=j&&u*prob[k][l]*prob[l][i]>1.e-6)
                patterns.push_back({u*prob[k][l]*prob[l][i],{i,j,k,l,i}});
          }
       }
       int len=min(int(patterns.size()),2*n);
       partial_sort(patterns.begin(),patterns.begin()+len,patterns.end(),greater<>());
       selected.clear();for(int t=0;t<len;t++)selected.push_back(move(patterns[t].second));
       dictionary(selected);
    }
    bool fb(bool finish,double pressure){
       if(sec()>cutoff)return false;
       objective=-accumulate(price,price+n,0.)/tau;
       for(int i=0;i<n;i++)zPrice[i]=exp(clamp(price[i]/tau,-130.,130.));
       const int L=letter.size();
       for(int t=0;t<n;t++){
          double *cur=prefix.data()+L*t;
          fill_n(cur,L,0.);
          if(!t)fill_n(cur,n,1.);
          else{
             auto prev=cur-L;
             for(int i=0;i<n;i++)if(prev[i]>1.e-18)addScaled(cur,arcK[i],prev[i],n);
             for(auto&v:sparse)cur[v.to]+=v.k*prev[v.from];
          }
          double z=0;
          for(int a=0;a<L;a++){
             int i=letter[a];cur[a]=max(0.,cur[a])*expt[t][i]*zPrice[i];
             if(a<n)z=max(z,cur[a]);
          }
          if(!(z>1.e-250))return false;
          factor[t]=z;objective+=log(z);
          double iz=1./z;
          for(int a=0;a<L;a++)cur[a]*=iz;
          copy_n(cur,n,fo[t]);
       }
       double finalMass=accumulate(fo[n-1],fo[n-1]+n,0.);
       objective+=log(finalMass);fill_n(occ,n,0.);expBill=0;
       if(finish){fill_n(late[n],n,0.);memset(adjustPair,0,sizeof(adjustPair));}
       vector<double> adj(L),prev(L),raw(L);
       fill_n(adj.data(),n,1.);
       alignas(64) double massleft[M]{},hist[M]{};
       for(int t=n-1;t>=0;t--){
          auto f=prefix.data()+L*t;
          fill_n(hist,n,0.);
          for(int a=0;a<L;a++)hist[letter[a]]+=adj[a]*f[a];
          double total=accumulate(hist,hist+n,0.);
          if(!(total>1.e-245))return false;
          for(int i=0;i<n;i++){
             double p=max(0.,hist[i]/total);
             occ[i]+=p;expBill+=p*pen[t][i];
             if(finish){
               double z=f[i]>1.e-190?p/f[i]:0.;
               ba[t][i]=adj[i]/total;
               u[t][i]=price[i]+eta*minPen[i]+tau*log(max(z,1.e-66));
               massleft[i]+=p;late[t][i]=massleft[i];
             }
          }
          if(!t)break;
          for(int a=0;a<L;a++){int i=letter[a];raw[a]=adj[a]*expt[t][i]*zPrice[i];}
          fill(prev.begin(),prev.end(),0.);
          for(int j=0;j<n;j++)if(raw[j]>1.e-18)addScaled(prev.data(),arcT[j],raw[j],n);
          double norm=1./(factor[t]*total);
          for(auto&v:sparse){
             double q=raw[v.to]*v.k;
             prev[v.from]+=q;
             if(finish)adjustPair[v.i][v.j]+=q*(f-L)[v.from]*norm;
          }
          double z=*max_element(prev.begin(),prev.begin()+n);
          if(!(z>1.e-245))return false;
          double iz=1./z;for(int a=0;a<L;a++)adj[a]=prev[a]*iz;
       }
       fit=0;for(int i=0;i<n;i++)fit+=fabs(occ[i]-1);
       fit/=n;
       if(finish)for(int i=0;i<n;i++)for(int t=0;t<n;t++)
          late[t][i]=pressure*tau*log(clamp(late[t][i]/max(1.e-20,occ[i]),1.e-7,1.));
       return true;
    }
