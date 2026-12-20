// Learn a potential in the entire frontier lattice from counterfactual
// choices. Realized total path scores remain invariant up to a constant.
struct Counter {
  struct Trial {
    Cut q; int tail,good;float trust;
    int count;uint16_t option[K];float initial[K];
  };
  vector<Trial> trials;
  float h[D][D]{},cost[N]{},rep[N]{};
  float &entry(int x,int y){return h[min(x,y)][max(x,y)];}
  float change(const Potential&d,int i,const Cut&q,float delta){
    float ret=cost[i];cost[i]+=delta;
    int a=d.axis[i],next=d.id(a,d.rank[i]+1);
    for(int b=0;b<d.m;b++)if(a!=b){
       int j=d.id(b,q.p[b]);
       auto &u=entry(i,j), &v=entry(next,j);
       ret+=v-u;
       v+=delta;u-=delta;
    }
    return ret;
  }
  void fit(const Potential&d,Schedule&f,const Forest&hist){
    for(int k=2;k<n;k++){
       for(int z=hist.start[k];z<hist.stop[k];z++){
          auto&x=hist.node[z];
          if(x.parent<0)continue;
          int i=x.task,j=hist.node[x.parent].task;
          Cut q=d.cover->flip(hist.node[x.parent].q);
          Trial a{q,i,j,sqrtf(x.mass),0,{},{}};
          for(int b=0;b<d.m;b++){
             int y=d.at[b][q.p[b]];
             if(y==n||!d.allowed(q,y,n-k+1))continue;
             a.option[a.count]=y;
             a.initial[a.count++]=f.gain[i][y]-f.charge(d,q,y);
          }
          if(a.count>1){
            trials.push_back(a);
            rep[j]+=a.trust;
          }
       }
    }
    // Project violated local inequalities in a shared state potential.
    for(int epoch=0;epoch<3;epoch++){
       if(epoch)reverse(trials.begin(),trials.end());
       for(auto &a:trials){
          int bad=-1;float alt=Bad,good=Bad;
          for(int k=0;k<a.count;k++){
             int j=a.option[k];
             float z=a.initial[k]+change(d,j,a.q,0);
             if(j==a.good)good=z;
             else if(z>alt){alt=z;bad=j;}
          }
          if(good==Bad||bad<0||good>=alt+.18f)continue;
          float r=min(.65f,alt+.18f-good)*min(1.f,a.trust*10.f/(rep[a.good]+1.f))/(4*d.m);
          change(d,a.good,a.q,r);change(d,bad,a.q,-r);
       }
    }
    for(int i=0;i<n;i++){
       int a=d.axis[i],next=d.id(a,d.rank[i]+1);
       f.base[i]-=cost[i];
       for(int b=0;b<d.m;b++)if(a!=b){
          int end=d.id(b,d.l[b]);
          float last=entry(next,end)-entry(i,end);
          f.base[i]-=last;
          for(int k=0;k<d.l[b];k++){
             int j=d.at[b][k];f.debit[i][j]-=entry(next,j)-entry(i,j)-last;
          }
       }
    }
  }
};
