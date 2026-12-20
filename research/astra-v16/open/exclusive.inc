// Exact separation of a family over contact subsets and progress subsets.
   float countMass[N][D]{},claim[N][D]{},discount[N][N]{};
   int added=0,terms=0;long long scanned=0;
   double priceTotal=0;
   static constexpr long long scalar=1000000;
   struct Violation{
      long long gap=0;
      int chain=-1;
      vector<int> edge;
      vector<bool> count;
   };
   float fraction(int x,int y,bool rev)const{
      if(rev)swap(x,y);
      return projected[x][y]/max({1.f,supply[x],demand[y]});
   }
   template<class Range>
   Violation split(int x,int a,bool rev,const Range &peers){
       Violation row;
       int L=l[a]+1, r=peers.size(),S=L+r,T=S+1;
       linecut::Dinic flow(T+1);
       flow.arc.reserve(2*(L+r+L*r));
       long long total=0;
       for(int i=0;i<r;i++){
          int y=peers[i];
          if(axis[y]==a)continue;
          long long cap=llround(fraction(x,y,rev)*scalar);
          total+=cap;flow.add(S,i,cap);
          for(int j=0;j<L;j++)flow.add(i,r+j,llround(countMass[y][id(a,j)]*scalar));
       }
       for(int j=0;j<L;j++)flow.add(r+j,T,llround(countMass[x][id(a,j)]*scalar));
       row.gap=total-flow.flow(S,T);
       if(row.gap>0){
          row.chain=a;
          for(int i=0;i<r;i++)if(flow.lev[i]>=0)row.edge.push_back(peers[i]);
          for(int j=0;j<L;j++)row.count.push_back(flow.lev[r+j]>=0);
       }
       scanned++;
       return row;
   }
   void separate(double until){
      for(bool rev:{false,true})for(int x=0;x<n;x++){
          if(sec()+.045>until)return;
          vector<int> peers;
          for(int y=0;y<n;y++)if(x!=y&&fraction(x,y,rev)>.01f)peers.push_back(y);
          if(peers.empty())continue;
          Violation best;
          for(int a=0;a<m;a++)if(a!=axis[x]){
             auto v=split(x,a,rev,peers);
             if(v.gap>best.gap)best=move(v);
          }
          int c=best.chain;if(c<0)continue;
          float fee=.5f*opt.thermal*best.gap/scalar;
          ++added;terms+=best.edge.size();priceTotal+=fee;
          for(int y:best.edge)(rev?discount[y][x]:discount[x][y])+=fee;
          for(int j=0;j<=l[c];j++){
             int z=id(c,j);
             if(best.count[j])claim[x][z]+=fee;
             else for(int y:best.edge)claim[y][z]+=fee;
          }
      }
   }
