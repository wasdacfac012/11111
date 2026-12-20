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
 int mode=argc>2?atoi(argv[2]):2; // 0 root-only; 1 subtour cuts; 2 plus path cuts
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
   auto nc=makeCuts(k.arcs,z,bad,mode>=2);
   if(nc.empty()){
      // Root had no detected structural violations. Do not manufacture cuts
      // or penalize an actually valid route; use the matching to construct.
      patch(getArcs(k),18);break;
   }
   for(auto&x:nc){cutCycles+=x.type==Cut::CYCLE;cutPaths+=x.type==Cut::PATH;apply(k.arcs,x,constant);}
   loose+=repair(k.arcs);repairs++;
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
