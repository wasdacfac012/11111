#include "ledger.hpp"
struct Span{int c,pref,suff; uint16_t seq[K];};
vector<Span> spans[Max];int card=0;
unordered_map<uint64_t,int> labels;
int id(uint64_t x){return labels.emplace(x,int(labels.size())).first->second;}
int order[K+1],lcost[K+1][Max],rcost[K+1][Max];
bool seen[Max];
L visits=0;
void grow(int depth,int paid){
 if(depth==k){
   uint64_t u=0,v=0;
   for(int i=0;i<k;++i){u=u*1000003u+order[i]+1;v=v*1000003u+order[i+1]+1;}
   int c=paid;
   for(int i=0;i<n;++i)c+=min(lcost[k][i],rcost[k][i]);
   ensure(c<lim,"terminal");
   spans[order[0]].push_back({c,id(u),id(v)});
   for(int j=0;j<k;j++)spans[order[0]].back().seq[j]=order[j+1];
   ensure(++card<=300000,"span cap");return;
 }
 for(const auto&e:out[order[depth]]){
   int y=e.y;
   if(seen[y]||paid+e.c+anchor[y]>=lim)continue;
   ++visits;
   L total=paid+e.c+anchor[y];
   int *left=lcost[depth+1],*right=rcost[depth+1];
   for(int i=0;i<n;i++){
     left[i]=min(lim,lcost[depth][i]+e.left[i]);
     right[i]=min(lim,rcost[depth][i]+e.right[i]);
     total+=min(left[i],right[i]);
   }
   if(total>=lim)continue;
   int next=paid+e.c+anchor[y];
   if(y==n){
     // The edge entering dummy forces every real task onto the left.
     // Traversing dummy resets every real task to the right.
     next=int(total);fill_n(left,n,lim);fill_n(right,n,0);
   }else{
     // y is on the right of every cut of the current component so far.
     next+=right[y];left[y]=0;right[y]=lim;
   }
   seen[y]=true;order[depth+1]=y;
   grow(depth+1,next);
   seen[y]=false;
 }
}
void generate(){
 for(int i=0;i<=n;i++){
   order[0]=i;seen[i]=true;grow(0,0);seen[i]=false;
 }
}
int radius;
vector<int> solution;
int node[Max];
int bill(const Span &s){
  int score=s.c;
  for(int a=0;a<k;a++)score+=node[s.seq[a]];
  return score;
}
L tally(const vector<int>&x){
 L tot=0;
 for(int i=0;i<=n;i++){
    int best=lim-2*radius;
    for(const auto &s:spans[i])best=min(best,bill(s)+x[s.pref]-x[s.suff]);
    tot+=best-k*node[i];
 }
 return tot;
}
void fitnode(int epochs){
 VD u(n+1),v(n+1),g(n+1),sqr(n+1);
 vector<int> empty(labels.size());
 L high=0;
 vector<int> result(n+1);
 vector<double> pool;
 for(int it=0;it<epochs;it++){
   double phase=double(it)/epochs,smooth=lim*.016*pow(.001,phase);
   double step=lim*.018*pow(.0001,phase)/k;
   fill(g.begin(),g.end(),-k);
   for(int i=0;i<=n;i++){
     pool.resize(spans[i].size());int pos=0;
     double mn=lim-2*radius;
     for(const auto &s:spans[i]){
       double f=s.c;for(int t=0;t<k;t++)f+=u[s.seq[t]];pool[pos++]=f;mn=min(mn,f);
     }
     double sm=exp((mn-(lim-2*radius))/smooth);
     for(auto&f:pool){f=(mn-f)/smooth;sm+=(f=f< -24.?0.:exp(f));}
     pos=0;
     for(const auto &s:spans[i]){
       double weight=pool[pos++]/sm;
       if(weight>0)for(int t=0;t<k;t++)g[s.seq[t]]+=weight;
     }
   }
   for(int i=0;i<=n;i++){
     v[i]=.85*v[i]+.15*g[i];
     sqr[i]=.98*sqr[i]+.02*g[i]*g[i];
     u[i]=clamp(u[i]+step*v[i]/(sqrt(sqr[i])+1.e-5),0.,double(lim));
     node[i]=int(round(u[i]));
   }
   if(it%10==0||it+1==epochs){
     L cur=tally(empty);if(cur>high)high=cur,copy_n(node,n+1,result.begin());
   }
 }
 copy(result.begin(),result.end(),node);
 cerr<<"node="<<high<<" ";
 for(int i=0;i<=n;i++)for(auto&s:spans[i])s.c=bill(s);
}
L value(const vector<int>&x){
  L tot=0;
  for(int i=0;i<=n;i++){
    int best=lim-2*radius;
    for(const auto &s:spans[i])best=min(best,s.c+x[s.pref]-x[s.suff]);
    tot+=best;
  }
  return tot;
}
// Smooth the per-root minimum only to propose prices. Verification uses integers.
L fit(int iterations){
 radius=lim/14;fitnode(iterations);
 int m=labels.size();
 VD x(m),grad(m),acc(m),vel(m);
 vector<int> z(m);
 L high=value(z);int record=0;solution=z;
 for(int it=1;it<=iterations;++it){
   double rate=double(it)/iterations;
   double smooth=lim*(.012*pow(.002,rate));
   double step=lim*(.018*pow(.001,rate));
   fill(grad.begin(),grad.end(),0);
   for(int i=0;i<=n;i++){
     double minv=lim-2*radius;
     for(const auto &s:spans[i])minv=min(minv,s.c+x[s.pref]-x[s.suff]);
     double sum=exp((minv-(lim-2*radius))/smooth);
     for(const auto &s:spans[i]){
       double d=(minv-s.c-x[s.pref]+x[s.suff])/smooth;
       if(d>-20)sum+=exp(d);
     }
     ensure(sum>0,"NaN gradient");
     for(const auto &s:spans[i]){
       double d=(minv-s.c-x[s.pref]+x[s.suff])/smooth;
       if(d>-20){double h=exp(d)/sum;grad[s.pref]+=h;grad[s.suff]-=h;}
     }
   }
   for(int j=0;j<m;j++){
     vel[j]=.85*vel[j]+.15*grad[j];
     acc[j]=.98*acc[j]+.02*grad[j]*grad[j];
     x[j]=clamp(x[j]+step*vel[j]/(sqrt(acc[j])+1e-5),-double(radius),double(radius));
     z[j]=int(round(x[j]));
   }
   L v=value(z);if(v>high){high=v;record=it;solution=z;}
 }
 cerr<<"it="<<record<<" labels="<<m<<" ";return high-k*accumulate(node,node+n+1,0LL);
}
int main(int argc,char**argv){
 try{
  ensure(argc>=4,"usage: spans <adaptive.nums> k cutoff [epochs]");
  AstraTextReader rd;ensure(rd.load()&&rd.finish(),"input");
  k=stoi(argv[2]);lim=stoi(argv[3]);ensure(k>=1&&k<=K&&lim>0&&lim<=10000000,"arguments");
  int last=lim, epochs=argc>4?stoi(argv[4]):300;
  ifstream f(argv[1]);readPrices(f);
  if(argc>7){
    ifstream seed(argv[7]); string line;getline(seed,line);
    int dummy;
    for(int i=0;i<=n;i++){
       seed>>anchor[i]>>dummy;
       ensure(seed&&0<=anchor[i]&&anchor[i]<=last,"warm prices");
    }
  }
  int initial=argc>5?stoi(argv[5]):last;
  ensure(initial>0&&initial<=last,"initial");
  for(lim=initial;lim<last;lim+=440000){
     for(int i=0;i<=n;i++)spans[i].clear();
     card=0;labels.clear();generate();radius=0;fitnode(120);
     for(int i=0;i<=n;i++)anchor[i]=min(last,anchor[i]+node[i]),node[i]=0;
     cerr<<"lim="<<lim<<" card="<<card<<" mass="<<accumulate(anchor,anchor+n+1,0LL)<<" sec="<<sec()<<"\n";
  }
  lim=last;
  for(int i=0;i<=n;i++)spans[i].clear();
  card=0;labels.clear();generate();
  L high=fit(epochs)-k*accumulate(anchor,anchor+n+1,0LL);
  if(argc>6){
    ofstream fp(argv[6]);
    fp<<k<<" "<<lim<<" "<<radius<<" "<<high<<" "<<labels.size()<<"\n";
    for(int i=0;i<=n;i++)fp<<anchor[i]<<" "<<node[i]<<"\n";
    for(auto [x,j]:labels)fp<<x<<" "<<solution[j]<<"\n";
    ensure(bool(fp),"write cert");
  }
  cout<<k<<" "<<lim<<" "<<n<<" "<<card<<" "<<visits<<" "<<base+ap<<" "<<high<<" "<<exact::show(exact::ub(H,base+ap-high/k))<<" "<<sec()<<"\n";
 }catch(exception&e){cerr<<e.what()<<"\n";return 1;}
}
