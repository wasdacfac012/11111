// Exact one-step reservation in all incident factors. Each queued branch
// represents all children still pending at a node, one is forced per pop.
struct Step{L key;int code;unsigned pending;int action;
 bool operator<(const Step&b)const{return key==b.key?code<b.code:key<b.key;}
};
L credit(const State&s){
 if(s.t==n)return 0;
 L best=-inf;
 for(int a=0;a<k;a++)if(s.progress[a]<zlen[a]){
   int x=C[a][s.progress[a]];
   if(s.t<Lo[x]||s.t>Hi[x]||(s.t&&w[s.last][x]==-inf))continue;
   bool ok=true;for(int b=0;b<k;b++)if(a!=b&&s.progress[b]<req[x][b]){ok=false;break;}
   if(!ok)continue;
   L v=s.t?w[s.last][x]-p[s.last]-q[x]:-q[x];
   if(v<=best)continue;
   for(auto el:incidence[a]){
      auto &f=factors[el.id];auto &b=f.D[f.idx(s.progress)+el.offset];
      if(b.slack>=inf){v=-inf;break;}
      v-=b.slack;if(v<=best)break;
   }
   best=max(best,v);
 }
 return best;
}
bool search(double limit,int mode){
 priority_queue<Step>heap;statesQ.reserve(limitNode+1000);
 State root{};root.bill=fixedBill;root.last=n;root.parent=-1;
 statesQ.push_back(root);rootCredit=-inf;
 for(int x=0;x<n;x++)if(!Lo[x])rootCredit=max(rootCredit,-q[x]);
 L base[Max]={};State opts[kc];
 for(int t=0;t<n;t++){
    const auto&s=statesQ.back();int count=extend(s,opts),choice=-1;
    for(int i=0;i<count;i++)if(opts[i].last==original[t])choice=i;
    if(choice<0)throw logic_error("parent missing");
    int id=statesQ.size();base[id]=opts[choice].loss-credit(opts[choice]);opts[choice].parent=id-1;statesQ.push_back(opts[choice]);dist[indexKey(statesQ.back())]=id+1;
 }
 completion(statesQ.back(),n);
 auto queue=[&](int id,State*opt,int m,unsigned mask){
   L best=-inf;int pick=-1;
   for(int i=0;i<m;i++)if(mask>>i&1){
      State &v=opt[i];int slot=indexKey(v);
      if(dist[slot]&&statesQ[dist[slot]-1].loss<=v.loss){dup++;mask^=1U<<i;continue;}
      L bound=credit(v);
      if(bound<=-inf/2){mask^=1U<<i;continue;}
      L key=base[v.t]-v.loss+bound;
      if(mode==1)key-=abs(v.t-n/2);
      if(key>best)best=key,pick=i;
   }
   if(pick>=0)heap.push({best,id,mask^(1U<<pick),pick});
 };
 for(int t=0;t<n;t++){int m=extend(statesQ[t],opts);queue(t,opts,m,(1U<<m)-1);}
 while(!heap.empty()&&statesQ.size()<limitNode){
    auto item=heap.top();heap.pop();int id=item.code;const State&s=statesQ[id];
    if((++settled&127)==0&&sec()>limit)break;
    if(id>n&&dist[indexKey(s)]!=id+1)continue;
    int count=extend(s,opts);
    if(item.pending)queue(id,opts,count,item.pending);
    State v=opts[item.action];int slot=indexKey(v);
    if(dist[slot]&&statesQ[dist[slot]-1].loss<=v.loss){dup++;continue;}
    v.parent=id;int code=statesQ.size();statesQ.push_back(v);dist[slot]=code+1;
    completion(v,code);distinct++;
    if(v.t==n)continue;
    int m=extend(v,opts);queue(code,opts,m,(1U<<m)-1);
    greatest=max(greatest,int(heap.size()));
 }
 return true;
}
