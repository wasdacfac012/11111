// Additive suffix distances. No witness input. This is a heuristic stopped search.
struct Book{vector<L>gapA,gapB,slackA,slackB;};
vector<Book> books;
void init(){
 for(auto&g:grids){
  int sz=g.can.size(),d=g.width;Book b;
  for(auto x:{&b.gapA,&b.gapB,&b.slackA,&b.slackB})x->assign(sz,inf);
  auto&u=cover.chains[g.a];auto&v=cover.chains[g.b];
  VL U(sz,-inf),V(sz,-inf),F(sz,-inf);F[sz-1]=0;
  for(int i=g.x;i>=0;i--)for(int j=g.y;j>=0;j--){
   int h=i*d+j;if(h==sz-1)continue;
   if(i<g.x&&(g.can[h+d]&1)&&F[h+d]>-inf){
    U[h]=F[h+d]-g.A[h+d];
    if(j<g.y&&V[h+d]>-inf)U[h]=max(U[h],V[h+d]+reduced(u[i],v[j])-g.A[h+d]);
   }
   if(j<g.y&&(g.can[h+1]&2)&&F[h+1]>-inf){
    V[h]=F[h+1]-g.B[h+1];
    if(i<g.x&&U[h+1]>-inf)V[h]=max(V[h],U[h+1]+reduced(v[j],u[i])-g.B[h+1]);
   }
   F[h]=max(U[h],V[h]);
   if(U[h]>-inf){b.gapA[h]=F[h]+g.A[h+d]-F[h+d];b.slackA[h]=F[h]-U[h];}
   if(V[h]>-inf){b.gapB[h]=F[h]+g.B[h+1]-F[h+1];b.slackB[h]=F[h]-V[h];}
  }
  if(F[0]!=pairDP(g))throw logic_error("forward vs reverse");
  books.push_back(move(b));
 }
}
struct Node{
 array<uint16_t,32> t{};L base=0,cmin=0,output=0,penalty=0,credit=0;
 int last=-1,len=0,parent=-1;
};
int frontJob(const Node&x,int b){return x.t[b]<(int)cover.chains[b].size()?cover.chains[b][x.t[b]]:-1;}
L credit(const Node&x){
 int i=x.last,a=cover.lane[i];L z=0;
 for(int b=0;b<k;b++){
   int j=frontJob(x,b);if(j<0)continue;
   L v=reduced(i,j);
   if(a!=b){
     int e=cover.index[a][b];auto&g=grids[e];int h=x.t[g.a]*g.width+x.t[g.b];
     v-=a<b?books[e].slackB[h]:books[e].slackA[h];
   }
   z=max(z,v);
 }
 return z;
}
struct Hash{
 size_t operator()(const array<uint16_t,33>&r)const noexcept{
   uint64_t h=r[32];for(int a=0;a<k;a++)h=(h^r[a])*1099511628211ULL;return h;
 }
};
int search(double stop,L rootUB){
 init();vector<Node> nodes;nodes.reserve(590000);
 priority_queue<pair<L,int>> open;
 unordered_map<array<uint16_t,33>,L,Hash> dist;
 int need[Max][32]{};
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(preds[i][j])need[i][cover.lane[j]]=max(need[i][cover.lane[j]],cover.offset[j]+1);
 Node root;root.cmin=fixedBill+cover.initialRemaining;root.credit=-inf;
 L end=-inf;
 for(int i=0;i<n;i++){
  if(Lo[i]==0)root.credit=max(root.credit,-q[i]);
  if(Hi[i]==n-1)end=max(end,-p[i]);
 }
 nodes.push_back(root);open.push({0,0});
 Seq best;long double bestS=-1;unsigned it=0,leaves=0;
 auto submit=[&](int idx){
   Seq a;while(idx){a.push_back(nodes[idx].last);idx=nodes[idx].parent;}
   reverse(a.begin(),a.end());Sol v=eval(a);if(v.bill>capB||v.bill!=nodes.back().cmin)throw logic_error("bill");
   ++leaves;
   L low=downward(Z(T)*v.arcs.gain,H)-T/500000*v.arcs.risk-upward(Z(T)*v.bill,capB);
   if(low>rootUB-nodes.back().base)throw logic_error("residual upper");
   auto value=100.L*(Q+v.arcs.gain)/(Q+100000LL*(n-1))*expl(-1.L*v.bill/capB-1.L*v.arcs.risk/500000);
   if(value>bestS){bestS=value;best=move(a);}
 };
 while(!open.empty()&&nodes.size()<580000&&sec()<stop){
  int id=open.top().second;open.pop();const Node x=nodes[id];
  if(x.len){
   array<uint16_t,33> key{};copy(x.t.begin(),x.t.end(),key.begin());key[32]=x.last;
   auto z=dist.emplace(key,x.base);
   if(!z.second){if(z.first->second<=x.base)continue;z.first->second=x.base;}
  }
  ++it;Node opts[32];int cnt=0;L cheapest=inf;
  int due=n;
  for(int b=0;b<k;b++){int j=frontJob(x,b);if(j>=0)due=min(due,Hi[j]);}
  for(int a=0;a<k;a++){
   int j=frontJob(x,a);if(j<0||x.len<Lo[j]||x.len>Hi[j]||(due<=x.len&&Hi[j]!=due))continue;
   if(x.len&&w[x.last][j]==-inf)continue;
   L loss=0,dc=0;bool ok=true;
   for(int b=0;b<k;b++)if(a!=b){
     if(need[j][b]>x.t[b]){ok=false;break;}
     int z=cover.index[a][b];auto& g=grids[z];int h=x.t[g.a]*g.width+x.t[g.b];
     L t=a<b?books[z].gapA[h]:books[z].gapB[h];if(t>=inf){ok=false;break;}
     loss+=t;
     L after=cover.cell(a,b,x.t[a]+1,x.t[b]);if(after>=INF){ok=false;break;}
     dc+=after-cover.cell(a,b,x.t[a],x.t[b])+job[j].tok*cover.prices[b][x.t[b]];
   }
   if(!ok||x.cmin+dc>capB)continue;
   Node y=x;y.t[a]++;y.last=j;y.len++;y.parent=id;y.cmin+=dc;
   int u=frontJob(y,a);if(u>=0)loss+=reduced(j,u);
   y.credit=credit(y);
   L delta=loss+x.credit-y.credit-(x.len?w[x.last][j]-p[x.last]-q[j]:-q[j]);
   if(y.len==n)delta+=end+p[j];
   if(delta<0)throw logic_error("negative reduced distance");
   y.base=x.base+delta;cheapest=min(cheapest,delta);
   opts[cnt++]=y;
  }
  for(int a=0;a<cnt;a++){
     auto &y=opts[a];y.penalty=x.penalty+(y.base-x.base-cheapest);
     int ix=nodes.size();nodes.push_back(y);
     if(y.len==n)submit(ix);
     else open.push({-y.penalty,ix});
  }
 }
 if(!best.empty()){for(int i:best)cout<<i+1<<" ";cout<<"\n";}
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(14)<<"{\"width\":"<<k<<",\"visits\":"<<it<<",\"nodes\":"<<nodes.size()<<",\"leaves\":"<<leaves<<",\"score\":"<<bestS<<",\"rss\":"<<ru.ru_maxrss<<",\"time\":"<<sec()<<"}\n";
 return best.empty()?3:0;
}
