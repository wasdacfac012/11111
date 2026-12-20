// Restricted recombination of two directed, feasible witnesses.
// Independent from AB-cycle/position-cycle crossover. Diagnostic, takes parent paths.
#define main warm_joint_unused
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/pareto_envelope.hpp"
using namespace routing;
using X=__int128_t;
struct Node {
 int l,r,len=0,mb,ma,leaf=-1;
 I64 o=0,f=0;
 vector<int> a,b;
};
struct Trace{int leaf=-1;shared_ptr<Trace> a,b;};
struct Lab{int first,last,g,r;I64 c;shared_ptr<Trace> t;};
struct Abort{};
struct Recomb {
 vector<Seq> block;
 vector<Node> tr;
 vector<int> bpos;
 int root=-1,choices=0,shifted=0,prime=0,revAdded=0;
 bool splitRev=true;
 Seq A,B;
 int work=0,total=0,peak=0,pass=0,mu=0,H=1;
 bool scalar=false;
 map<pair<int,int>,vector<Lab>> memo;
 vector<Lab> emp;
 int maxWork=2000000, maxPool=24000, maxFront=512;
 long double best=-1;
 Seq ans;
 int nn,nbl,rootLabels=0,frontComplete=0,budgetFeasible=0,winFail=0,uncertain=0;
 Recomb(Seq a,Seq b,bool sr=true):splitRev(sr),A(a),B(b),nn(n) {
  // Match maximal common forward runs; no edge reversal allowed.
  vector<int> nx(n,-1),which(n,-1);
  for(int i=1;i<n;i++) nx[B[i-1]]=B[i];
  for(int i=0;i<n;i++){
    if(i==0||nx[A[i-1]]!=A[i])block.emplace_back();
    which[A[i]]=block.size()-1;block.back().push_back(A[i]);
  }
  nbl=block.size();bpos.assign(nbl,-1);
  int t=0;for(int i=0;i<n;i++)if(!i||which[B[i]]!=which[B[i-1]])bpos[which[B[i]]]=t++;
  vector<vector<char>> com(nbl,vector<char>(nbl));
  vector<int> minStart(nbl,nbl),maxEnd(nbl,-1);
  for(int l=0;l<nbl;l++){int mi=bpos[l],ma=bpos[l];for(int r=l;r<nbl;r++){
   mi=min(mi,bpos[r]);ma=max(ma,bpos[r]);
   if(ma-mi==r-l){com[l][r]=1;minStart[r]=min(minStart[r],l);maxEnd[l]=max(maxEnd[l],r);}
  }}
  // Strong intervals: no common interval crosses either boundary.
  // Precompute running minima/maxima along each fixed l, O(m²).
  vector<pair<int,int>> intervals;
  for(int l=0;l<nbl;l++){
   int left=nbl,right=-1;
   for(int r=l;r<nbl;r++){
    if(r>l){left=min(left,minStart[r-1]);right=max(right,maxEnd[r]);}
    if(com[l][r]&&left>=l&&right<=r) intervals.emplace_back(l,r);
   }
  }
  sort(intervals.begin(),intervals.end(),[](auto x,auto y){return x.first!=y.first?x.first<y.first:x.second>y.second;});
  vector<int> stack;
  for(auto [l,r]:intervals){
   while(!stack.empty()&&tr[stack.back()].r<l)stack.pop_back();
   int id=tr.size(),mi=nbl; for(int i=l;i<=r;i++)mi=min(mi,bpos[i]);
   Node z;z.l=l;z.r=r;z.mb=mi;z.ma=l;z.len=0;
   if(l==r)z.leaf=l;
   tr.push_back(z);
   if(stack.empty()){if(root!=-1)throw logic_error("forest");root=id;}
   else {if(tr[stack.back()].r<r)throw logic_error("crossing");tr[stack.back()].a.push_back(id);}
   stack.push_back(id);
  }
  int sz=tr.size();
  for(int i=sz-1;i>=0;i--){
   if(tr[i].leaf<0){
    auto ch=tr[i].a,bb=ch;
    sort(bb.begin(),bb.end(),[&](int u,int v){return tr[u].mb<tr[v].mb;});
    auto reverseCh=ch;reverse(reverseCh.begin(),reverseCh.end());
    if(splitRev&&ch.size()>2&&bb==reverseCh){
     // All unions of consecutive children are common intervals. Add a
     // balanced decomposition, allowing independent reversals.
     int mid=ch.size()/2;
     int u=revTree(ch,0,mid),v=revTree(ch,mid,ch.size());
     tr[i].a={u,v};tr[i].b={v,u};
    } else {
     tr[i].b=bb;
     if(ch.size()>2&&ch!=bb&&bb!=reverseCh)prime++;
    }
   }
   finish(i);
  }
  vector<int> posA(n),posB(n);for(int i=0;i<n;i++){posA[A[i]]=i;posB[B[i]]=i;}
  for(auto &z:tr){
   if(z.a!=z.b){choices++;
    int first=block[z.l].front(),pA=n,pB=n;
    for(int i=z.l;i<=z.r;i++){pA=min(pA,posA[block[i].front()]);pB=min(pB,posB[block[i].front()]);}
    shifted+=(pA!=pB);
   }
  }
 }
 int revTree(const vector<int>& c,int l,int r){
  if(r-l==1)return c[l];
  int mid=(l+r)/2,u=revTree(c,l,mid),v=revTree(c,mid,r);
  Node z;z.l=tr[u].l;z.r=tr[v].r;z.mb=min(tr[u].mb,tr[v].mb);z.ma=z.l;
  z.a={u,v};z.b={v,u};int i=tr.size();tr.push_back(z);revAdded++;finish(i);return i;
 }
 void finish(int i){auto &z=tr[i];if(z.leaf>=0){for(int u:block[z.leaf]){z.len++;z.o+=job[u].tok;z.f+=job[u].fee;}}
  else{for(int c:z.a){z.len+=tr[c].len;z.o+=tr[c].o;z.f+=tr[c].f;}}}
 X penalty(Lab x){return X(500000)*x.c+X(capB)*x.r;}
 X objective(Lab x){return X(500000)*capB*x.g-X(H)*capB*x.r-X(H)*500000*x.c*(1+mu);}
 bool dom(const Lab&x,const Lab&y){return x.c<=y.c&&x.g>=y.g&&penalty(x)<=penalty(y);}
 void add(vector<Lab>& out,Lab x,shared_ptr<Trace> a={},shared_ptr<Trace>b={}){
  if(!scalar&&fixedBill+x.c>capB)return;
  for(auto &y:out)if(x.first==y.first&&x.last==y.last){
   if(scalar?objective(y)>=objective(x):dom(y,x))return;
  }
  auto cut=remove_if(out.begin(),out.end(),[&](const Lab&y){
   return x.first==y.first&&x.last==y.last&&(scalar?objective(x)>objective(y):dom(x,y));});
  out.erase(cut,out.end());
  if(a&&b)x.t=make_shared<Trace>(Trace{-1,a,b});
  out.push_back(move(x));peak=max(peak,(int)out.size());
  if((int)out.size()>maxFront&&!scalar)throw Abort{};
  if((int)out.size()>24000)throw Abort{};
 }
 vector<Lab> const& solve(int id,int pos){
  auto key=make_pair(id,pos);
  auto it=memo.find(key);if(it!=memo.end())return it->second;
  auto &z=tr[id];
  if(pos<0||pos+z.len>n)return emp;
  vector<Lab> out;
  if(z.leaf>=0){auto &s=block[z.leaf];
   Lab x{s.front(),s.back(),0,0,0,make_shared<Trace>(Trace{z.leaf,{},{}})};
   I64 ctx=0;int p=-1;bool ok=true;
   for(int u:s){
    if(pos<Lo[u]||pos>Hi[u]){ok=false;break;}pos++;
    if(p!=-1){x.g+=arc[p][u].gain;x.r+=arc[p][u].risk;}
    x.c+=ctx*job[u].fee;ctx+=job[u].tok;p=u;
   }
   if(ok)out.push_back(x);else winFail++;
  }else{
   for(int opt=0;opt<1+(z.a!=z.b);opt++){
    const auto &ord=opt?z.b:z.a;
    vector<Lab> cur;I64 ctx=0;int at=pos;bool first=true;
    for(int c:ord){
     auto &q=solve(c,at);at+=tr[c].len;
     if(first){cur=q;first=false;}else{
      vector<Lab> nx;
      for(auto &x:cur)for(auto &y:q){
       if(++work>maxWork)throw Abort{};
       Lab v{x.first,y.last,x.g+y.g+arc[x.last][y.first].gain,
          x.r+y.r+arc[x.last][y.first].risk,x.c+y.c+ctx*tr[c].f,{}};
       add(nx,v,x.t,y.t);
      }
      cur=move(nx);
     }
     ctx+=tr[c].o;
     if(cur.empty())break;
    }
    for(auto &x:cur)add(out,x);
   }
  }
  total+=out.size();if(total>maxPool&&!scalar)throw Abort{};
  if(total>80000)throw Abort{};
  return memo.emplace(key,move(out)).first->second;
 }
 long double score(Sol s){if(s.bill>capB)return -1;
   long double den=Q+100000.L*(n-1); return 100.L*(den?(Q+I64(s.arcs.gain))/den:1)*expl(-s.bill/(long double)capB-s.arcs.risk/500000.L);}
 void extract(shared_ptr<Trace> t,Seq &p){if(t->leaf>=0){auto &s=block[t->leaf];p.insert(p.end(),s.begin(),s.end());}else{extract(t->a,p);extract(t->b,p);}}
 void check(Seq p){
  auto s=eval(p);if(s.bill>capB)return;
  long double v=score(s);
  if(ans.empty()){best=v;ans=move(p);return;}
  auto y=eval(ans);
  I64 xs=Q+I64(s.arcs.gain),xy=Q+I64(y.arcs.gain);
  if(n==1&&!Q)xs=xy=1;
  X js=X(500000)*s.bill+X(capB)*s.arcs.risk;
  X jy=X(500000)*y.bill+X(capB)*y.arcs.risk;
  if(xs>=xy&&js<=jy){if(xs>xy||js<jy){best=v;ans=move(p);}return;}
  if(xs<=xy&&js>=jy)return;
  auto is=astra_pareto::exp_interval(s.bill,s.arcs.risk,capB);
  auto iy=astra_pareto::exp_interval(y.bill,y.arcs.risk,capB);
  if(X(xs)*is.lo>X(xy)*iy.hi){best=v;ans=move(p);}
  else if(!(X(xs)*is.hi<X(xy)*iy.lo))uncertain++;
 }
 void run(bool exactOnly=false){
  check(A);check(B);
  if(n==1){best=score(eval(A));return;}
  auto cycle=[&](bool sc,int h,int m){
   scalar=sc;H=max(1,h);mu=m;memo.clear();work=total=0;pass++;
   try{
    auto &rs=solve(root,0);rootLabels+=rs.size();
    for(auto &x:rs){
     if(x.c+fixedBill>capB)continue;
     budgetFeasible++;
     Seq p;extract(x.t,p);auto e=eval(p);
     if(e.bill!=x.c+fixedBill||e.arcs.gain!=x.g||e.arcs.risk!=x.r)throw logic_error("label audit failed");
     check(move(p));
    }
    if(!sc){frontComplete=1;return true;}
   }catch(const Abort&){if(exactOnly)throw;}
   return false;
  };
  if(cycle(false,1,0))return;
  auto a=eval(A),b=eval(B);
  int h=Q+(score(a)>score(b)?a.arcs.gain:b.arcs.gain);
  for(int m:{0,1,4,16})cycle(true,h,m);
  int h2=Q+eval(ans).arcs.gain;if(h2!=h)cycle(true,h2,0);
 }
};
Seq load_path(const char* fn){ifstream f(fn);Seq p;int u;while(f>>u)p.push_back(u-1);if(!f.eof()||eval(p).bill>capB)throw logic_error("invalid parent");return p;}
int main(int argc,char**argv){
 try{
  if(argc<3)throw logic_error("usage: warm_hier parentA parentB [no_reversal]");
  AstraTextReader rd;if(!rd.load())throw logic_error("invalid instance");
  auto a=load_path(argv[1]),b=load_path(argv[2]);
  Recomb rc(a,b,argc<4);
  rc.run();
  for(int i=0;i<n;i++)cout<<rc.ans[i]+1<<(i+1<n?' ':'\n');
  cerr<<setprecision(15)<<"{\"n\":"<<n<<",\"blocks\":"<<rc.nbl<<",\"choices\":"<<rc.choices
   <<",\"shifted_choices\":"<<rc.shifted<<",\"prime\":"<<rc.prime<<",\"added_reverse\":"<<rc.revAdded
   <<",\"complete_restricted_front\":"<<rc.frontComplete<<",\"passes\":"<<rc.pass
   <<",\"root_labels\":"<<rc.rootLabels<<",\"feasible_labels\":"<<rc.budgetFeasible<<",\"peak\":"<<rc.peak
   <<",\"uncertain_comparisons\":"<<rc.uncertain<<",\"window_fail\":"<<rc.winFail<<",\"score_a\":"<<(double)rc.score(eval(a))
   <<",\"score_b\":"<<(double)rc.score(eval(b))<<",\"score\":"<<(double)rc.best<<",\"seconds\":"<<sec()<<"}\n";
 }catch(const exception&e){cerr<<e.what()<<'\n';return 2;}
}
