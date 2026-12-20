    // Exact Gibbs partial matchings on bounded components of the AP support.
    struct Table {
       int component[2*M],id[2*M],offset[2*M];
       vector<Arc> weak[2*M];
       vector<float> diff;
       vector<int> groups[2*M];
       vector<pair<int,double>> incident[2*M];
       int nc=0;
    } T;
    static constexpr int vcLimit=14;
    void prepareRook(){
       struct Pair{int x,y;double p;};
       vector<Pair> edges;
       int nc=2*(n+1),head[2*M];
       for(int i=0;i<nc;i++){
          head[i]=i; T.groups[i]={i};T.incident[i].clear();T.weak[i].clear();
       }
       for(int i=0;i<=n;i++)for(Arc a:outflow[i]){
          double p=a.w/max({1.f,startFlow.out[i],startFlow.in[a.x]});
          edges.push_back({i,n+1+a.x,p});
       }
       sort(edges.begin(),edges.end(),[](const Pair&x,const Pair&y){return x.p>y.p;});
       for(auto e:edges){
          int l=head[e.x],r=head[e.y];if(l==r)continue;
          if(T.groups[l].size()+T.groups[r].size()>vcLimit)continue;
          if(T.groups[l].size()<T.groups[r].size())swap(l,r);
          for(int a:T.groups[r])head[a]=l,T.groups[l].push_back(a);
          T.groups[r].clear();
       }
       double slack[2*M];fill_n(slack,nc,1.);
       for(auto e:edges)if(head[e.x]==head[e.y]){
          slack[e.x]-=e.p;slack[e.y]-=e.p;
       }
#ifdef CROSS
       else{
          float z=log1p(-e.p);
          T.weak[e.x].push_back({e.y-n-1,z});T.weak[e.y].push_back({e.x,z});
       }
#endif
       for(auto e:edges)if(head[e.x]==head[e.y]){
          double w=e.p*(1-e.p)/(slack[e.x]*slack[e.y]);
          T.incident[e.x].emplace_back(e.y,w);T.incident[e.y].emplace_back(e.x,w);
       }
       T.nc=0;T.diff.clear();
       vector<double> z(1<<vcLimit);
       for(int i=0;i<nc;i++)if(!T.groups[i].empty()){
          auto&group=T.groups[i];
          int c=T.nc++,size=group.size(),full=(1<<size)-1;
          T.offset[c]=int(T.diff.size());T.diff.resize(T.diff.size()+full+1);
          startFlow.bits[c]=full;
          for(int j=0;j<size;j++)T.component[group[j]]=c,T.id[group[j]]=1<<j;
          z[0]=1;
          for(int mask=1;mask<=full;mask++){
             int first=group[__builtin_ctz(mask)],left=mask&(mask-1);
             double sum=z[left];
             for(auto [v,w]:T.incident[first])if(left&T.id[v])sum+=w*z[left^T.id[v]];
             z[mask]=sum;
          }
          for(int mask=0;mask<=full;mask++)
            T.diff[T.offset[c]+mask]=float(log(z[mask]*z[full^mask]/z[full]));
       }
    }
    inline float at(int c,int v)const{return T.diff[T.offset[c]+v];}
    float rowCondition(int pos,int tail,const Mask&rem)const{
       auto &q=r0[pos];int c=T.component[tail],m=q.bits[c];
       float a=q.value+at(c,m^T.id[tail])-at(c,m);
#ifdef CROSS
       for(auto e:T.weak[tail])a+=e.x==n||rem.has(due[e.x])?e.w:-e.w;
#endif
       return a;
    }
    float colCondition(int pos,int tail,int j,const Mask&rem)const{
       j+=n+1;auto &q=r0[pos];int c=T.component[j],m=q.bits[c];
       if(c==T.component[tail])m^=T.id[tail];
       float a=at(c,m^T.id[j])-at(c,m);
#ifdef CROSS
       for(auto e:T.weak[j])a+=e.x!=n&&rem.has(due[e.x])?e.w:-e.w;
#endif
       return a;
    }
    void copyFlow(int pos,int tail,int j,float value){
       auto &q=r0[pos];r1.emplace_back();
       auto &x=r1.back();x.value=value;
       memcpy(x.bits,q.bits,sizeof(x.bits[0])*T.nc);
       x.bits[T.component[tail]]^=T.id[tail];j+=n+1;
       x.bits[T.component[j]]^=T.id[j];
    }
