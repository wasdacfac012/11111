// Conflict-driven repair of an arc assignment. Experimental primal decoder.
// Build: g++ -O3 -std=c++17 -march=native AstraConflict.cpp -o AstraConflict
#define ASTRA_CUTS_NO_MAIN
#include "AstraCuts.cpp"
#undef ASTRA_CUTS_NO_MAIN
namespace conflict{
using namespace cuts;
using namespace blocks;
using namespace routing;
struct Lock{int i,j;double value;};
struct PairEvidence{int a,b;};
struct RepairLog{
 long long pairs=0,pairDelete=0,cycleDelete=0,pathDelete=0,dagDelete=0,hallDelete=0,mergeReject=0,billDelete=0,runs=0;
 int remainingMin=Max,remainingMax=0;
};
RepairLog stats;
bool crossAfter(int a,int b,int c,int d){ // at least one of {a,b} required before {c,d}
 return graph.succ[a][c]||graph.succ[a][d]||graph.succ[b][c]||graph.succ[b][d];
}
bool pairConflict(const Lock&A,const Lock&B){
 int a=A.i,b=A.j,c=B.i,d=B.j;
 if(b==c&&d==a)return true; // directed 2-cycle
 if(b==c||d==a){
   int i=b==c?a:c,j=b==c?b:d,k=b==c?d:b;
   int lo=max({Lo[i],Lo[j]-1,Lo[k]-2}),hi=min({Hi[i],Hi[j]-1,Hi[k]-2});
   if(lo>hi||graph.succ[j][i]||graph.succ[k][i]||graph.succ[k][j])return true;
   BS s=graph.succ[i]&graph.prec[k];s.reset(j);
   return s.any();
 }
 if(a==c||b==d)return true; // impossible matching coexistence (generally absent)
 int l1=max(Lo[a],Lo[b]-1),h1=min(Hi[a],Hi[b]-1);
 int l2=max(Lo[c],Lo[d]-1),h2=min(Hi[c],Hi[d]-1);
 bool first=!crossAfter(c,d,a,b)&&l1+2<=h2;
 bool second=!crossAfter(a,b,c,d)&&l2+2<=h1;
 return !first&&!second;
}
vector<PairEvidence> pairCuts(const vector<Lock>&v){
 vector<PairEvidence>ans;
 for(int a=0;a<int(v.size());a++)for(int b=a+1;b<int(v.size());b++)if(pairConflict(v[a],v[b]))ans.push_back({a,b});
 return ans;
}
vector<Lock> locks(Check&M){
 vector<Lock>v;auto base=getArcs(M);
 for(auto&x:base){
   auto a=arc[x.i][x.j];double q=double(a.gain)/c.H-double(a.risk)/500000.;
   double value=max(.00001,.65*max(0.,q)+x.weight);
   v.push_back({x.i,x.j,value});
 }
 return v;
}
struct Fragment{
 Seq task,edge; // edge indices between consecutive tasks
 int lo=0,hi=n-1;L o=0,p=0,bill=0;
};
struct Partition{
 vector<Fragment> a;
 vector<int> owner,at;
 Partition(const vector<Lock>&v,const vector<char>&on):owner(n,-1),at(n,-1){
   vector<int>in(n,-1),out(n,-1);
   for(int k=0;k<int(v.size());k++)if(on[k]){out[v[k].i]=k;in[v[k].j]=k;}
   for(int h=0;h<n;h++)if(in[h]<0){
     Fragment p;int i=h;
     while(true){
       int r=p.task.size();owner[i]=a.size();at[i]=r;
       p.task.push_back(i);p.lo=max(p.lo,Lo[i]-r);p.hi=min(p.hi,Hi[i]-r);
       p.bill+=p.o*job[i].fee;p.o+=job[i].tok;p.p+=job[i].fee;
       if(out[i]<0)break;int k=out[i];p.edge.push_back(k);i=v[k].j;
     }
     a.push_back(move(p));
   }
   for(int i=0;i<n;i++)if(owner[i]<0)throw logic_error("cyclic lock graph");
 }
 Seq segment(int id,int u,int v)const{
   int l=min(at[u],at[v]),h=max(at[u],at[v]);
   return Seq(a[id].edge.begin()+l,a[id].edge.begin()+h);
 }
 Seq badPath()const{
   Seq best;
   for(auto&b:a)if(b.task.size()>1){
     int m=b.task.size();
     for(int i=0;i+1<m;i++){
       int lo=Lo[b.task[i]],hi=Hi[b.task[i]];
       BS seen;seen[b.task[i]]=1;
       for(int j=i+1;j<m;j++){
         int d=j-i,v=b.task[j];lo=max(lo,Lo[v]-d);hi=min(hi,Hi[v]-d);
         bool bad=lo>hi||(graph.succ[v]&seen).any();seen[v]=1;
         bad|=(graph.succ[b.task[i]]&graph.prec[v]&~seen).any();
         if(bad){
            if(best.empty()||d<int(best.size()))best=Seq(b.edge.begin()+i,b.edge.begin()+j);
            break;
         }
       }
     }
   }
   return best;
 }
 Seq badDag()const{
   int m=a.size();
   vector<vector<pair<int,int>>> proof(m,vector<pair<int,int>>(m,{-1,-1}));
   vector<vector<int>> adj(m);
   for(int u=0;u<n;u++)for(size_t v=graph.succ[u]._Find_first();v<(size_t)n;v=graph.succ[u]._Find_next(v)){
      int x=owner[u],y=owner[v];if(x==y)continue;
      if(proof[x][y].first<0)proof[x][y]={u,int(v)},adj[x].push_back(y);
   }
   // A cycle of quotient blocks proves impossibility independently of
   // the rest of each block, once each incoming/outgoing endpoint pair
   // is linked by its forced internal path.
   vector<int>color(m),parent(m,-1);Seq cycle;
   function<bool(int)>dfs=[&](int x){
      color[x]=1;
      for(int y:adj[x]){
         if(!color[y]){parent[y]=x;if(dfs(y))return true;}
         else if(color[y]==1){
           for(int z=x;;z=parent[z]){cycle.push_back(z);if(z==y)break;}
           reverse(cycle.begin(),cycle.end());return true;
         }
      }
      color[x]=2;return false;
   };
   for(int i=0;i<m&&cycle.empty();i++)if(!color[i])dfs(i);
   Seq support;
   for(int k=0;k<int(cycle.size());k++){
      int len=cycle.size(),i=cycle[k],before=cycle[(k+len-1)%len],after=cycle[(k+1)%len];
      auto z=segment(i,proof[before][i].second,proof[i][after].first);
      support.insert(support.end(),z.begin(),z.end());
   }
   if(!cycle.empty()&&support.empty())throw logic_error("invalid empty quotient conflict");
   return support;
 }
 Seq badHall()const{
   // Raw occupation envelopes are derivable solely from windows and
   // internal contiguous arcs; no propagated quotient information.
   vector<vector<int>> sum(n+1,vector<int>(n+1));
   for(auto&b:a){
     int len=b.task.size(),l=b.lo,r=b.hi+len-1;
     if(l>r||l<0||r>=n)throw logic_error("window conflict not removed");
     sum[l][r]+=len;
   }
   int bestL=-1,bestR=-1,deficit=0;
   for(int l=n-1;l>=0;l--)for(int r=0;r<n;r++){
      sum[l][r]+=sum[l+1][r]+(r?sum[l][r-1]-sum[l+1][r-1]:0);
      if(l<=r&&sum[l][r]-(r-l+1)>deficit){deficit=sum[l][r]-(r-l+1);bestL=l;bestR=r;}
   }
   Seq support;
   if(bestL>=0)for(auto&b:a)if(b.lo>=bestL&&b.hi+int(b.task.size())-1<=bestR)support.insert(support.end(),b.edge.begin(),b.edge.end());
   if(bestL>=0&&support.empty())throw logic_error("original raw Hall infeasible");
   return support;
 }
};
int weak(const Seq&x,const vector<Lock>&v,const vector<double>&jitter){
 int pick=-1;double w=1e100;
 for(int k:x)if(jitter[k]*v[k].value<w){w=jitter[k]*v[k].value;pick=k;}
 return pick;
}
void removeSubcycles(const vector<Lock>&v,vector<char>&on,const vector<double>&jitter){
 vector<int>nx(n,-1),col(n);
 for(int k=0;k<int(v.size());k++)if(on[k])nx[v[k].i]=k;
 for(int i=0;i<n;i++)if(!col[i]){
   Seq p;int j=i;
   while(j>=0&&!col[j]){col[j]=1;p.push_back(j);j=nx[j]<0?-1:v[nx[j]].j;}
   if(j>=0&&col[j]==1){
      Seq z;auto it=find(p.begin(),p.end(),j);
      for(;it!=p.end();it++)z.push_back(nx[*it]);
      int k=weak(z,v,jitter);on[k]=0;stats.cycleDelete++;
   }
   for(int j:p)col[j]=2;
 }
}
// The first pass performs weighted deletion on pairwise incompatible locks.
// Later passes extract a short proof, and release exactly one member.
bool repairPack(const vector<Lock>&v,const vector<PairEvidence>&pairs,Pack &target,int variant){
 int k=v.size();vector<char>on(k,1);
 vector<double>jitter(k,1);
 vector<vector<int>> adj(k);vector<int>degree(k);
 for(auto&x:pairs){adj[x.a].push_back(x.b);adj[x.b].push_back(x.a);degree[x.a]++;degree[x.b]++;}
 for(int i=0;i<k;i++)jitter[i]=variant?exp((rnd()-.5)*1.6):1;
 for(;;){
   int pick=-1;double z=1e100;
   for(int i=0;i<k;i++)if(on[i]&&degree[i]){
      double t=v[i].value*jitter[i]/(degree[i]);
      if(t<z){z=t;pick=i;}
   }
   if(pick<0)break;
   on[pick]=0;stats.pairDelete++;
   for(int i:adj[pick])if(on[i])degree[i]--;
 }
 removeSubcycles(v,on,jitter);
 for(int it=0;it<k&&sec()<stopAt-.08;it++){
    Partition p(v,on);
    Seq bad=p.badPath();
    if(!bad.empty()){on[weak(bad,v,jitter)]=0;stats.pathDelete++;continue;}
    bad=p.badDag();
    if(!bad.empty()){on[weak(bad,v,jitter)]=0;stats.dagDelete++;continue;}
    bad=p.badHall();
    if(!bad.empty()){on[weak(bad,v,jitter)]=0;stats.hallDelete++;continue;}
    Pack q(true);
    for(int i=0;i<k;i++)if(on[i]&&!q.mergeArc(v[i].i,v[i].j,n)){
       on[i]=0;stats.mergeReject++;
    }
    if(!q.propagate()){
       Seq all;for(int i=0;i<k;i++)if(on[i])all.push_back(i);
       if(all.empty())return false;
       on[weak(all,v,jitter)]=0;stats.mergeReject++;continue;
    }
    Compact model(q);
    if(model.base>capB){
       // Heuristic budget repair: split the least useful retained edge
       // relative to reverse Smith penalty of the two adjacent jobs.
       int w=-1;double z=neg;
       for(int i=0;i<k;i++)if(on[i]){
          auto x=v[i];L d=max<L>(0,job[x.i].tok*job[x.j].fee-job[x.j].tok*job[x.i].fee);
          double t=(double(d)/capB+1e-8)/(v[i].value*jitter[i]);
          if(t>z){z=t;w=i;}
       }
       if(w<0)return false;
       on[w]=0;stats.billDelete++;continue;
    }
    target=move(q);return true;
 }
 return false;
}
int run(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 stopAt=argc>1?min(4.,atof(argv[1])):1.7;
 int mode=argc>2?atoi(argv[2]):1;
 if(argc>3)rng.seed(strtoull(argv[3],nullptr,10));
 Pack simple(false);if(!simple.propagate())return 3;trials(simple,18);double unit=bestScore;
 int alpha=0;for(int i=0;i<n;i++)if(!job[i].tok)alpha=1;
 int H=max(1,Q+(best.empty()?85000*(n-1):eval(best).arcs.gain));
 if(n<2){for(int x:best)cout<<x+1<<' ';cout<<'\n';return best.empty()?3:0;}
 c.build(alpha,0,M,H,n>=350?18:32);graph.build();
 Check k;k.verify({},0,false);
 if(sec()<stopAt*.30&&n>=15){opt.build(7,k.arcs);opt.lbfgs(24,.005,min(stopAt*.40,sec()+.22));Check q;q.verify(opt.x,0,false);if(q.top<k.top)k=move(q);}
 auto cand=getArcs(k);patch(cand,12);double root=bestScore;
 auto v=locks(k);auto pairs=pairCuts(v);stats.pairs=pairs.size();double rootTime=sec();
 // mode=0 same root candidates without conflict-directed deletion
 int good=0;double baseRepair=bestScore;int repeats=0;
 for(int r=0;sec()<stopAt-.08;r++){
   repeats++;
   if(mode==0){patch(cand,6);continue;}
   Pack p(true);long long oldValid=totalValid;
   if(repairPack(v,pairs,p,r)){
      int remain=n-p.m;stats.remainingMin=min(stats.remainingMin,remain);stats.remainingMax=max(stats.remainingMax,remain);
      trials(p,8);good+=totalValid>oldValid;
   }
   if(r==0)baseRepair=bestScore;
   // For repeated attempts vary allowed locks and favor compatibility.
   if(best.empty()&&sec()>stopAt-.18)trials(simple,12);
 }
 cerr<<setprecision(12)<<"mode="<<mode<<" unit="<<unit<<" root="<<root<<" first_repair="<<baseRepair<<" best="<<bestScore<<" repeats="<<repeats<<" pair_conflicts="<<stats.pairs
  <<" pair_del="<<stats.pairDelete<<" cycle_del="<<stats.cycleDelete<<" path_del="<<stats.pathDelete<<" dag_del="<<stats.dagDelete
  <<" hall_del="<<stats.hallDelete<<" merge_del="<<stats.mergeReject<<" bill_del="<<stats.billDelete
  <<" retained_min="<<(stats.remainingMin==Max?0:stats.remainingMin)<<" retained_max="<<stats.remainingMax
  <<" good_pack="<<good<<" valid="<<totalValid<<"/"<<totalTrial<<" root_time="<<rootTime<<" sec="<<sec()<<'\n';
 if(best.empty())return 3;for(int x:best)cout<<x+1<<' ';cout<<'\n';return 0;
}
}
#ifndef ASTRA_CONFLICT_NO_MAIN
int main(int argc,char**argv){try{return conflict::run(argc,argv);}catch(exception&e){cerr<<e.what()<<'\n';return 2;}}
#endif
