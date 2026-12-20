// Induced subgraph replay over all retained prefix sets, recovering arbitrary
// missing action edges even when the original expansion kept only two ends.
struct AllReplay {
   vector<Cut> set[N];
   vector<uint64_t> back[N];
   long long captured=0,states=0,arcs=0,cross=0;
   bool recover(const Potential&d,const Explore&e,double until){
      // Largest descendant depth in the retained trace forest.
      vector<uint16_t> last(e.trace.size()/2);
      const int lag=32-__builtin_clz(unsigned(max(1,n)));
      int count=0;
      for(int t=e.depth;t>=1;t--){
         int first=e.offset[t]/2,stop=t<e.depth?e.offset[t+1]/2:int(last.size());
         int base=t>1?e.offset[t-1]/2:0;
         for(int i=first;i<stop;i++){
            int k=last[i]=max<uint16_t>(last[i],t);
            if(k>=min(e.depth,t+lag))++count;
            if(t==1)continue;
            for(int a=0;a<2;a++){
               unsigned v=e.trace[2*i+a];if((v&511u)>=unsigned(n))continue;
               int pos=base+(v>>10);
               if(pos>=first)return false;
               last[pos]=max<uint16_t>(last[pos],k);
            }
         }
      }
      if(captured+count>2000000)return false;
      vector<Cut> prior(1),next;
      for(int t=1;t<=e.depth;t++){
         if(sec()>until)return false;
         int first=e.offset[t],stop=t<e.depth?e.offset[t+1]:int(e.trace.size());
         auto&v=set[d.reverse?n-t:t];
         next.resize((stop-first)/2);
         for(int i=first;i<stop;i+=2)if(last[i/2]>=min(e.depth,t+lag)){
            unsigned z=e.trace[i];int x=z&511;
            if(x>=n||int(z>>10)>=int(prior.size()))return false;
            Cut q=prior[z>>10];++q.p[d.axis[x]];
            next[(i-first)/2]=q;
            v.push_back(d.reverse?d.cover->flip(q):q);++captured;
         }
         next.swap(prior);
      }
      return true;
   }
   using Z=__int128;
   struct Row{Z best[K];uint16_t mask;};
   static constexpr Z neg=-(Z(1)<<124);
   Z optimum=neg;
   bool solve(const Cover&c,int H,double until){
      set[0].assign(1,Cut{});set[n].assign(1,c.flip({}));
      vector<Row> old(1),now;old[0].mask=0;
      vector<Z> w(n*n);
      I64 sum[N]{};
      for(int a=0;a<c.m;a++){
         I64 s=0;
         for(int j=0;j<c.l[a];j++){
             int x=c.at[a][j];s+=job[x].tok;sum[x]=s;
         }
      }
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)
          w[x*n+y]=Z(500000LL*arc[x][y].gain-1LL*H*arc[x][y].risk)*capB;
      for(int k=1;k<=n;k++){
         if(sec()>until)return false;
         auto&prev=set[k-1];auto&v=set[k];
         int b=1;while(b<2*int(v.size()+prev.size()))b*=2;
         vector<int> table(b,-1);
         int m=0;
         for(auto q:v){
             int h=q.hash()&(b-1);
             while(table[h]>=0&&!(v[table[h]]==q))h=(h+1)&(b-1);
             if(table[h]<0)table[h]=m,v[m++]=q;
         }
         v.resize(m);states+=m;
         fill(table.begin(),table.end(),-1);
         for(int i=0;i<int(prev.size());i++)if(k==1||old[i].mask){
             int h=prev[i].hash()&(b-1);
             while(table[h]>=0)h=(h+1)&(b-1);
             table[h]=i;
         }
         now.resize(m);back[k].resize(m);
         for(int i=0;i<m;i++){
             Cut q=v[i];auto&r=now[i];r.mask=0;
             I64 tok=0;
             for(int a=0;a<c.m;a++)if(q.p[a])tok+=sum[c.at[a][q.p[a]-1]];
             for(int a=0;a<c.m;a++)if(q.p[a]){
                int x=c.at[a][--q.p[a]];
                auto add=[&](){
                   if(Lo[x]>=k||Hi[x]<k-1)return;
                   int h=q.hash()&(b-1);
                   while(table[h]>=0&&!(prev[table[h]]==q))h=(h+1)&(b-1);
                   if(table[h]<0)return;
                   for(int y:pre[x])if(q.p[c.axis[y]]<=c.idx[y])return;
                   auto&s=old[table[h]];
                   Z best=k==1?0:neg;int winner=0;
                   for(unsigned f=s.mask;f;f&=f-1){
                      int z=__builtin_ctz(f),y=c.at[z][q.p[z]-1];
                      Z t=s.best[z]+w[y*n+x];++cross;
                      if(t>best)best=t,winner=z;
                   }
                   if(best==neg)return;
                   ++arcs;r.mask|=1u<<a;
                   r.best[a]=best-Z(500000)*H*(tok-job[x].tok)*job[x].fee;
                   back[k][i]|=uint64_t(winner)<<(4*a);
                };add();++q.p[a];
             }
         }
         old.swap(now);
      }
      if(old.empty()||!old[0].mask)return false;
      for(unsigned f=old[0].mask;f;f&=f-1){
          int a=__builtin_ctz(f);Cut q=c.flip({});Seq p(n);
          optimum=max(optimum,old[0].best[a]);
          for(int t=n;t>0;t--){
             int i=find(set[t].begin(),set[t].end(),q)-set[t].begin();
             if(i==int(set[t].size()))return false;
             p[t-1]=c.at[a][--q.p[a]];
             a=(back[t][i]>>(4*a))&15u;
          }
          keep(p);
      }
      return true;
   }
};
