// Short priced paths give admissible cost-to-go. This logic is shared between
// forward generation and reverse replay, but the two passes use opposite graphs.
constexpr int LEN=6;
int cutoff;
struct Orient{const Arc* e; int y,w;};
struct Bound{int y,c;};
vector<Orient> nbr[Max];
vector<Bound> table[LEN+1][Max];
int tail[K+1][Max],L0[LEN+1][Max],R0[LEN+1][Max],cost[LEN+1][Max];
bool active[Max],fw;
L shortVisits;
void relax(int first,int u,int depth,int paid,int lower){
 for(auto [e,y,w]:nbr[u]){
   if(lower+w>=cutoff)break; if(active[y])continue;
   ++shortVisits;
   int *l=L0[depth+1],*r=R0[depth+1];L bound=paid+w;
   auto &left=fw?e->left:e->right;
   auto &right=fw?e->right:e->left;
   for(int j=0;j<n;j++){
     l[j]=L0[depth][j]+left[j];r[j]=R0[depth][j]+right[j];
     bound+=min(l[j],r[j]);
   }
   if(bound>=cutoff)continue;
   int &x=cost[depth+1][y];
   x=min(int(bound),x);
   if(depth+1>=min(k,LEN))continue;
   int next=paid+w;
   if(y==n){next=int(bound);fill_n(l,n,lim);fill_n(r,n,0);}
   else {next+=r[y];l[y]=0;r[y]=lim;}
   active[y]=true;relax(first,y,depth+1,next,int(bound));active[y]=false;
 }
}
void prepare(bool forward){
 fw=forward;
 // During intermediate stages lim can be smaller than the prepared edge cutoff.
 cutoff=min(lim,1250000+int(1LL*lim*LEN/k));
 for(int i=0;i<=n;i++)nbr[i].clear();
 for(int i=0;i<=n;i++)for(auto&e:out[i]){
   int x=forward?i:e.y,y=forward?e.y:i;
   int w=e.c+anchor[e.y];
   if(w<lim)nbr[x].push_back({&e,y,w});
 }
 for(int i=0;i<=n;i++){
   for(int h=1;h<=LEN;h++)fill_n(cost[h],n+1,cutoff);
   sort(nbr[i].begin(),nbr[i].end(),[](auto x,auto y){return x.w<y.w;});
   active[i]=true;relax(i,i,0,0,0);active[i]=false;
   for(int h=1;h<=LEN;h++){
     auto&v=table[h][i];v.clear();
     for(int j=0;j<=n;j++)if(cost[h][j]<cutoff)v.push_back({j,cost[h][j]});
   }
 }
 int least[K+1]{};
 for(int t=1;t<=k;t++){
   least[t]=lim;
   for(int i=0;i<=n;i++){
     int best=0;
     for(int h=1;h<=min(t,LEN);h++){
       int val=cutoff+least[t-h];
       for(auto z:table[h][i])val=min(val,z.c+tail[t-h][z.y]);
       best=max(best,val);
     }
     tail[t][i]=min(lim,best);least[t]=min(least[t],tail[t][i]);
   }
 }
}
