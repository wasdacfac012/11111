// Independent experiment: assignment-compatible subtour and infeasible-path cuts.
// Build: g++ -O3 -std=c++17 -march=native AstraCuts.cpp -o AstraCuts
#define ASTRA_BLOCKS_NO_MAIN
#include "AstraBlocks.cpp"
namespace cuts{
using namespace routing;
using namespace blocks;
struct Cut{
 enum Type{CYCLE,PATH} type;
 Seq rows;      // cycle vertices, or sources of selected path edges
 Seq targets;   // only for PATH
 L rhs,lambda;
};
struct Summary{
 vector<Seq> cycles;
 Seq route;
 int realCycles=0,bad=0,longest=0;
};
Summary inspect(const Match&M){
 Summary z;vector<char>seen(n+1);
 for(int i=0;i<=n;i++)if(!seen[i]){
    bool dep=false;Seq p;int j=i;
    while(!seen[j]){seen[j]=1;p.push_back(j);dep|=j==n;j=M.mate[j];}
    if(dep){auto it=find(p.begin(),p.end(),n);rotate(p.begin(),it,p.end());z.route=Seq(p.begin()+1,p.end());}
    else{z.realCycles++;z.cycles.push_back(p);}
    z.longest=max(z.longest,int(p.size())-dep);
 }
 return z;
}
struct PathViolation{Seq p;int reason;};
vector<PathViolation> paths(const Summary&z,int horizon){
 vector<PathViolation> ans;
 auto scan=[&](const Seq&v,bool circ){
   int m=v.size();if(m<2)return;
   for(int i=0;i<m;i++){
     int l=Lo[v[i]],h=Hi[v[i]];bitset<Max> seen;seen[v[i]]=1;
     int cap=min(horizon,circ?m-1:m-i-1);
     for(int d=1;d<=cap;d++){
        int j=v[(i+d)%m];int reason=0;
        l=max(l,Lo[j]-d);h=min(h,Hi[j]-d);
        if(l>h)reason=1;
        if((graph.succ[j]&seen).any())reason=2;
        seen[j]=1;
        if((graph.succ[v[i]]&graph.prec[j]&~seen).any())reason=3;
        if(reason){
          Seq x;for(int k=0;k<=d;k++)x.push_back(v[(i+k)%m]);
          ans.push_back({move(x),reason});break;
        }
     }
   }
 };
 scan(z.route,false);for(auto&p:z.cycles)scan(p,true);return ans;
}
// Maintain optimal assignment and its dual after decreasing a subset of
// weights. Because -weight only increases, the old min-cost dual remains
// feasible. Preserve every still-tight matched edge and augment loose rows.
// All arithmetic integer, identical optimum to a fresh solve.
int repair(Match&M){
 int n=M.n;
 int loose=0;
 for(int i=0;i<n;i++)if(M.mate[i]>=0){
   int j=M.mate[i];
   if(-M.w[i][j]-M.u[i]-M.v[j]>0){M.mate[i]=-1;M.owner[j]=-1;loose++;}
 }
 vector<int> from(n);vector<L> value(n);
 for(int i=0;i<n;i++)if(M.mate[i]<0){
   int j=n;M.owner[j]=i;fill(value.begin(),value.end(),inf);bitset<Max+1>seen;
   do{
     int a=M.owner[j],b=-1;L dd=inf;seen.set(j);
     for(int h=0;h<n;h++)if(!seen[h]){
       if(M.w[a][h]!=-inf){L z=-M.w[a][h]-M.u[a]-M.v[h];if(z<value[h])value[h]=z,from[h]=j;}
       if(value[h]<dd)dd=value[h],b=h;
     }
     if(b<0)throw logic_error("repair no assignment");
     for(int h=0;h<=n;h++){
       if(seen[h])M.u[M.owner[h]]+=dd,M.v[h]-=dd;
       else if(h<n&&value[h]<inf)value[h]-=dd;
     }
     j=b;
   }while(M.owner[j]!=-1);
   while(j!=n){int h=from[j];M.owner[j]=M.owner[h];j=h;}
 }
 M.score=0;
 for(int j=0;j<n;j++){
   int i=M.owner[j];M.mate[i]=j;
   if(i<0||M.w[i][j]==-inf||M.u[i]+M.v[j]+M.w[i][j]!=0)throw logic_error("repair mismatch");
   M.score+=M.w[i][j];
 }
 return loose;
}
L swapGap(const Match&M,int a,int b){
 int x=M.mate[a],y=M.mate[b];
 if(M.w[a][y]==-inf||M.w[b][x]==-inf)return inf;
 return M.w[a][x]+M.w[b][y]-M.w[a][y]-M.w[b][x];
}
L step(const Match&M,const Cut&c){
 bitset<Max+1>set;for(int a:c.rows)set[a]=1;
 L minGap=inf;
 for(int a:c.rows)for(int b=0;b<=n;b++)if(a!=b){
   int k=c.type==Cut::CYCLE?(!set[b]):(1+int(set[b]));
   if(!k)continue;
   L d=swapGap(M,a,b);
   if(d!=inf)minGap=min(minGap,d/k);
 }
 // Heuristic quantity: each exchange gives a feasible alternative in the
 // assignment, and the ratio estimates the kink of the dual function.
 // The bound remains valid for any nonnegative step, even if this overshoots.
 L fallback=T/max(200,n*15);
 L cap=T/max(80,n/3);
 if(minGap==inf)minGap=fallback;
 return max<L>(1,min(cap,max<L>(fallback/30,minGap)+fallback/100+1));
}
void apply(Match&M,const Cut&c,L&constant){
 if(c.lambda<=0)return;
 constant+=c.rhs*c.lambda;
 if(c.type==Cut::CYCLE){
   for(int a:c.rows)for(int b:c.rows)if(M.w[a][b]!=-inf)M.w[a][b]-=c.lambda;
 }else for(int k=0;k<(int)c.rows.size();k++){
   int a=c.rows[k],b=c.targets[k];
   if(M.w[a][b]!=-inf)M.w[a][b]-=c.lambda;
 }
}
// Exact cheapest alternating cycle that breaks this cut at the CURRENT
// assignment. For PATH force a matched edge to change; for CYCLE require
// at least one row to leave the selected subset (or its complement).
// For each eligible start row a, reverse Dijkstra computes dist(b,a).
// The loss is min r(a,M[b])+dist(b,a).
L minBreak(const Match&M,const Cut&cut){
 bitset<Max+1>S;for(int i:cut.rows)S[i]=1;
 Seq starts=cut.rows;
 if(cut.type==Cut::CYCLE&&int(starts.size())>(n+1)/2){
   starts.clear();for(int i=0;i<=n;i++)if(!S[i])starts.push_back(i);
 }
 // Use exact break computation for short cuts only.
 if(starts.size()>16)return inf;
 vector<L>d(n+1);
 bitset<Max+1>done;
 L delta=inf;
 for(int a:starts){
   fill(d.begin(),d.end(),inf);d[a]=0;done.reset();
   for(int h=0;h<=n;h++){
      int y=-1;L z=inf;
      for(int j=0;j<=n;j++)if(!done[j]&&d[j]<z)z=d[j],y=j;
      if(y<0||z>=delta)break;
      done[y]=1;int col=M.mate[y];
      for(int x=0;x<=n;x++)if(!done[x]&&M.w[x][col]!=-inf){
         L r=-M.w[x][col]-M.u[x]-M.v[col];
         d[x]=min(d[x],z+r);
      }
   }
   for(int b=0;b<=n;b++)if(b!=a&&d[b]<inf){
      if(cut.type==Cut::CYCLE&&S[a]==S[b])continue;
      int col=M.mate[b];if(M.w[a][col]==-inf)continue;
      L r=-M.w[a][col]-M.u[a]-M.v[col];
      delta=min(delta,r+d[b]);
   }
 }
 return delta;
}
int used(const Match&M,const Cut&x){
 if(x.type==Cut::PATH){
    int k=0;for(int h=0;h<int(x.rows.size());h++)k+=M.mate[x.rows[h]]==x.targets[h];
    return k;
 }
 bitset<Max+1>s;for(int a:x.rows)s[a]=1;
 int k=0;for(int a:x.rows)k+=s[M.mate[a]];return k;
}
L coord(Match &M,Cut c,L&co,int&repairCount,int&looseCount,const double cutoff){
 const L delta=minBreak(M,c);
 const L removedMax=c.type==Cut::CYCLE?min(c.rows.size(),size_t(n+1)-c.rows.size()):c.rows.size();
 const L old=M.score;
 L safe=delta<inf?delta/removedMax:0;
 L upper=delta<inf?delta+1:c.lambda;
 // At lambda=delta+1 the min-loss alternating cycle is strictly better
 // than the originally violating match, because it removes >=1 selected arc.
 // Dinkelbach ratio step finds a smaller crossing point; integer rounding
 // keeps this alternative strictly preferred, which helps primal structure.
 unique_ptr<Match> best;
 L bestValue=old,bestLambda=0;
 for(int i=0;i<5&&sec()<cutoff;i++){
    c.lambda=max<L>(1,upper);
    auto q=make_unique<Match>(M);L cc=0;
    apply(*q,c,cc);looseCount+=repair(*q);repairCount++;
    L v=q->score+cc;
    int count=used(*q,c);
    // Store a coordinate improvement, or tiny roundoff-level increase if
    // a different structurally feasible matching is exposed.
    if(v<bestValue||(v<=bestValue+removedMax&&count<=c.rhs)){
      bestValue=v;bestLambda=c.lambda;best=move(q);
    }
    const Match* cur=q?q.get():best.get();
    if(count<=c.rhs&&cur){
      L den=c.rhs+1-count;
      L loss=old-(cur->score+c.lambda*count);
      L next=max<L>(1,loss/den+1);
      if(next>=c.lambda)break;
      upper=next;
    }else if(count>c.rhs){
      // Possible only when no exact minBreak was computed or a degenerate
      // integer assignment remained optimal at/before the crossing.
      if(c.lambda>=T/max(80,n/3))break;
      upper=2*c.lambda;
    }else break;
 }
 // A proven non-overrunning coordinate step guarantees exact dual decrease
 // at least floor(delta / maximum removed). Preserve this fallback.
 if(safe>0&&(old-safe<bestValue)&&sec()<cutoff){
   c.lambda=safe;auto q=make_unique<Match>(M);L cc=0;
   apply(*q,c,cc);looseCount+=repair(*q);repairCount++;
   L v=q->score+cc;
   if(v>old-safe)throw logic_error("safe cut step was not safe");
   if(v<bestValue){bestValue=v;bestLambda=safe;best=move(q);}
 }
 if(best){
   M=move(*best);co+=bestLambda*c.rhs;
 }
 return bestLambda;
}
vector<Cut> makeCuts(const Match&M,const Summary&z,const vector<PathViolation>&v,bool withPaths){
 vector<Cut> ans;
 for(auto &p:z.cycles){Cut x{Cut::CYCLE,p,{},L(p.size()-1),0};x.lambda=step(M,x);ans.push_back(move(x));}
 if(!withPaths)return ans;
 vector<int>order(v.size());iota(order.begin(),order.end(),0);
 sort(order.begin(),order.end(),[&](int i,int j){return v[i].p.size()<v[j].p.size();});
 // Add disjoint short conflict paths as targeted cuts. The cut family is
 // incomplete by design; this only affects the strength of its dual.
 BS touched;
 for(int h:order){
   auto&p=v[h].p;
   bool overlap=false;for(int k=0;k+1<(int)p.size();k++)overlap|=touched[p[k]];
   if(overlap)continue;
   Cut x{Cut::PATH,Seq(p.begin(),p.end()-1),Seq(p.begin()+1,p.end()),L(p.size()-2),0};
   x.lambda=step(M,x);
   for(int a:x.rows)touched[a]=1;
   ans.push_back(move(x));
   if(ans.size()>=z.cycles.size()+size_t(max(3,n/18)))break;
 }
 return ans;
}
void patch(const vector<Candidate>&initial,int reps){
 for(int t=0;t<reps&&sec()<stopAt-.045;t++){
   Pack p(true);auto a=initial;
   int limit=2+t%6;
   for(auto&x:a)x.weight+=((rnd()-.5)*.0003);
   sort(a.begin(),a.end(),[](auto&x,auto&y){return x.weight>y.weight;});
   double select=0.50+0.09*(t%6);
   for(auto&x:a)if(rnd()<select)p.mergeArc(x.i,x.j,limit);
   if(p.propagate())trials(p,3);
 }
}
int run(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 double total=argc>1?atof(argv[1]):2.0;stopAt=min(4.,total);
 int mode=argc>2?atoi(argv[2]):3; // 0 root-only; 1 batch subtour; 2 batch with path; 3 coordinate both; 4 coordinate cycle
 int loops=argc>3?atoi(argv[3]):80;
 if(argc>4)rng.seed(strtoull(argv[4],nullptr,10));
 Pack single(false);if(!single.propagate())return 3;trials(single,18);double unitScore=bestScore;
 if(n==1||sec()>stopAt-.15){for(int x:best)cout<<x+1<<' ';cout<<'\n';return best.empty()?3:0;}
 int alpha=0;for(int i=0;i<n;i++)if(!job[i].tok)alpha=1;
 int H=max(1,Q+(best.empty()?85000*(n-1):eval(best).arcs.gain));
 c.build(alpha,0,M,H,n>=350?18:32);
 graph.build();
 Check k;k.verify({},0,false);
 if(sec()<stopAt*.30&&n>=15){
   opt.build(7,k.arcs);opt.lbfgs(24,.005,min(stopAt*.40,sec()+.22));
   Check q;q.verify(opt.x,0,false);
   if(q.top<k.top)k=move(q);
 }
 auto initial=getArcs(k);auto z0=inspect(k.arcs);auto bad0=paths(z0,n);
 if(z0.realCycles==0)offer(z0.route,n);
 patch(initial,12);
 const double rootScore=bestScore;const L root=k.top;L constant=0,dualBest=root;
 int cutCycles=0,cutPaths=0,minCycles=z0.realCycles,minBad=bad0.size(),largest=z0.longest,connected=0,clean=0;
 int iter=0,loose=0,repairs=0;
 const L fixed=-downward(Z(T/M)*M*c.C,capB);
 double rootTime=sec();
 for(;iter<loops&&sec()<stopAt-.10;iter++){
   Summary z=inspect(k.arcs);auto bad=paths(z,n);
   minCycles=min(minCycles,z.realCycles);minBad=min<int>(minBad,bad.size());largest=max(largest,z.longest);
   if(z.realCycles==0){connected++;clean+=bad.empty();offer(z.route,n);}
   if(mode==0){patch(initial,6);continue;}
   auto nc=makeCuts(k.arcs,z,bad,mode==2||mode==3);
   if(nc.empty()){
      // Root had no detected structural violations. Do not manufacture cuts
      // or penalize an actually valid route; use the matching to construct.
      patch(getArcs(k),18);break;
   }
   if(mode<3){
     for(auto&x:nc){cutCycles+=x.type==Cut::CYCLE;cutPaths+=x.type==Cut::PATH;apply(k.arcs,x,constant);}
     loose+=repair(k.arcs);repairs++;
   }else{
     // Shortest disjoint structural violation, alternating between the two
     // classes when possible. Each accepted coordinate has a safe fallback.
     int pick=-1;auto key=[&](const Cut&x){return make_pair((iter%2==0)?(x.type!=Cut::CYCLE):(x.type!=Cut::PATH),x.rows.size());};
     for(int t=0;t<int(nc.size());t++)if(pick<0||key(nc[t])<key(nc[pick]))pick=t;
     auto x=nc[pick];
     if(coord(k.arcs,x,constant,repairs,loose,stopAt-.10)>0){
       cutCycles+=x.type==Cut::CYCLE;cutPaths+=x.type==Cut::PATH;
     }else{ // no progress on the selected inequality: try a different one
       for(int t=0;t<int(nc.size())&&sec()<stopAt-.11;t++)if(t!=pick){
          x=nc[t];if(coord(k.arcs,x,constant,repairs,loose,stopAt-.10)>0){
             cutCycles+=x.type==Cut::CYCLE;cutPaths+=x.type==Cut::PATH;break;
          }
       }
     }
   }
   L dual=k.arcs.score+k.slot.score+constant;dualBest=min(dualBest,dual);
   auto zz=inspect(k.arcs);
   if(zz.realCycles==0)offer(zz.route,n);
   if(iter%2==0)patch(getArcs(k),4);
 }
 if(sec()<stopAt-.07)patch(mode?getArcs(k):initial,60);
 while(sec()<stopAt-.045&&best.empty())trials(single,18);
 auto end=inspect(k.arcs);auto badEnd=paths(end,n);
 cerr<<"mode="<<mode<<" iterations="<<iter<<" unit="<<setprecision(12)<<unitScore
 <<" root_primal="<<rootScore<<" best_primal="<<bestScore
 <<" cycles_start="<<z0.realCycles<<" cycles_min="<<minCycles<<" cycles_end="<<end.realCycles
 <<" bad_start="<<bad0.size()<<" bad_min="<<minBad<<" bad_end="<<badEnd.size()<<" connected="<<connected<<" clean="<<clean
 <<" longest_start="<<z0.longest<<" longest_max="<<largest<<" added_cycles="<<cutCycles<<" added_paths="<<cutPaths
 <<" avg_loose="<<(repairs?1.*loose/repairs:0)<<" root_bound="<<exact::show(exact::ub(H,root+fixed))<<" best_bound="<<exact::show(exact::ub(H,dualBest+fixed))
 <<" root_time="<<rootTime<<" sec="<<sec()<<" valid="<<totalValid<<"/"<<totalTrial<<'\n';
 if(best.empty())return 3;for(int x:best)cout<<x+1<<' ';cout<<'\n';return 0;
}
}
#ifndef ASTRA_CUTS_NO_MAIN
int main(int argc,char**argv){try{return cuts::run(argc,argv);}catch(exception&e){cerr<<e.what()<<'\n';return 2;}}

#endif
