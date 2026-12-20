// Sweep the graph's price threshold, then enumerate potentially better resource labels.
// Truncation on time or capacity leaves the last feasible candidate.
if(best<=0||sec()>until-.05)return;
struct Traj{int g,r,end,parent;L fee;};
struct Support{int from=0,to=0; double best=-1e40;L cheap=INF;};
vector<Support> suffix(history.size());
const double lambda=ub;
const double vm=lambda*(h/capB);
for(int z=first[n];z<(int)history.size();z++)suffix[z].best=0,suffix[z].cheap=0;
for(int z=int(history.size())-1;z>0;z--){
  auto &q=history[z];const auto&s=suffix[z];
  if(s.cheap>=INF)continue;
  for(int t=q.parent;t>=0;t=history[t].group){
    int x=history[t].pos;
    auto arcval=rev?arc[q.pos][x]:arc[x][q.pos];
    auto &v=suffix[t];
    v.best=max(v.best,s.best+arcval.gain-vr*arcval.risk-vm*q.inc);
    v.cheap=min(v.cheap,s.cheap+q.inc);
  }
}
double threshold=h*log(best*(Q+100000.*(n-1))/(100*h))-(Q-h)+vm*floorCost-(lambda-1)*h;
if(suffix[0].best<threshold-1e-6)return;
vector<Traj> labels;labels.reserve(500000);labels.push_back({0,0,n,-1,0});
suffix[0].to=1;
for(int depth=1;depth<=n;depth++){
  if(sec()>=until-.01)return;
  int lo=first[depth],hi=depth<n?first[depth+1]:history.size();
  auto dominates=[&](const Traj &x,const Traj &y){
      if(x.fee>y.fee)return false;
      L mass=Q+x.g+(x.g>=y.g?(n-depth)*100000LL:0);
      if(!mass)return false;
      return Z(500000)*capB*(x.g-y.g)>=Z(mass)*(Z(500000)*(x.fee-y.fee)+Z(capB)*(x.r-y.r));
  };
  for(int z=lo;z<hi;z++){
    auto &here=suffix[z];const auto &q=history[z];
    if(here.cheap>=INF||d[z].f+here.best<threshold-1e-6)continue;
    here.from=labels.size();
    for(int p=q.parent;p>=0;p=history[p].group){
      int x=history[p].pos;
      auto e=rev?arc[q.pos][x]:arc[x][q.pos];
      const auto &v=suffix[p];
      for(int a=v.from;a<v.to;a++){
        const auto &old=labels[a];
        Traj t{old.g+e.gain,old.r+e.risk,q.pos,a,old.fee+q.inc};
        if(t.fee+floorCost+here.cheap>capB||t.g-vr*t.r-vm*t.fee+here.best<threshold-1e-6)continue;
        bool reject=false;
        for(int i=here.from;i<(int)labels.size();){
          if(dominates(labels[i],t)){reject=true;break;}
          if(dominates(t,labels[i])){labels[i]=labels.back();labels.pop_back();}
          else ++i;
        }
        if(!reject){
          if(labels.size()>=499999||int(labels.size())-here.from>=1024)return;
          labels.push_back(t);
        }
      }
    }
    here.to=labels.size();
    if(depth==n)for(int i=here.from;i<here.to;i++){
      auto &t=labels[i];double pts=100.*(Q+t.g)/(Q+100000.*(n-1))*exp(-t.r/500000.-double(t.fee+floorCost)/capB);
      if(pts>best){
        Seq cand(n);int j=i;
        for(int u=n-1;u>=0;u--){cand[rev?n-1-u:u]=labels[j].end;j=labels[j].parent;}
        auto sol=eval(cand);
        ensure(sol.bill==floorCost+t.fee&&sol.bill<=capB&&sol.arcs.gain==t.g&&sol.arcs.risk==t.r,"verification");
        best=pts;path=cand;
      }
    }
  }
}
cerr<<"labels="<<labels.size()<<" ";
