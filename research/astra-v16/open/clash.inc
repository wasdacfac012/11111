// Price incompatible disjoint contacts without enumerating all O(n^4) pairs.
struct Coexistence {
    int p[N][K]{},s[N][K]{};
    float H[N][N]{};
    template<class Dst> void init(const Dst& d) {
       for(int x=0;x<n;x++){
          copy_n(d.l,d.m,s[x]);
          for(int y=0;y<n;y++){
             int a=d.axis[y];
             if((d.reverse?succs[x]:preds[x])[y])p[x][a]=max(p[x][a],d.rank[y]+1);
             if((d.reverse?preds[x]:succs[x])[y])s[x][a]=min(s[x][a],d.rank[y]);
          }
       }
    }
    template<class Dst> static float weight(const Dst& d,int x,int y){
        float p=d.projected[x][y]/max({1.f,d.supply[x],d.demand[y]});
        return -log1pf(-clamp(p,0.f,.99999f));
    }
    template<class Dst> void rebuild(const Dst& d){
       for(int a=0;a<d.m;a++)for(int i=0;i<d.l[a];i++){
          int x=d.at[a][i],prev=i?d.at[a][i-1]:-1;
          for(int b=0;b<d.m;b++){
             float total=0;
             for(int j=d.l[b]-1;j>=0;j--){
                int y=d.at[b][j];
                total+=weight(d,x,y)+weight(d,y,x);
                H[x][y]=total+(i?H[prev][y]:0);
             }
          }
       }
    }
    template<class Dst> float loss(const Dst&d,int x,int y)const{
       int lo[K],hi[K],a=d.axis[x],b=d.axis[y];
       for(int c=0;c<d.m;c++)lo[c]=max(p[x][c],p[y][c]),hi[c]=min(s[x][c],s[y][c]);
       lo[a]=min(lo[a],d.rank[x]);lo[b]=min(lo[b],d.rank[y]);
       hi[a]=max(hi[a],d.rank[x]+1);hi[b]=max(hi[b],d.rank[y]+1);
       int left[K],right[K],l=0,r=0;
       for(int c=0;c<d.m;c++){
          if(lo[c])left[l++]=d.at[c][lo[c]-1];
          if(hi[c]<d.l[c])right[r++]=d.at[c][hi[c]];
       }
       float price=0;
       for(int i=0;i<l;i++)for(int j=0;j<r;j++)price+=H[left[i]][right[j]];
       return price;
    }
} clash;
