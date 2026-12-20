// Independent global multi-cut fragment reorder, C++17.
// Warm mode reads an internally-produced seed path (development or integrated pipeline).
// Standalone has an input-only constructor; no stored answers.
#include <bits/stdc++.h>
using namespace std;
namespace astra_blockdp {
using I=long long; using U=uint32_t;
const int N=501; constexpr I INF=LLONG_MAX/8;
using Clock=chrono::steady_clock;
auto beginTime=Clock::now();
double sec(){return chrono::duration<double>(Clock::now()-beginTime).count();}
double deadline=4.04;
mt19937_64 rng(15076213);
double rnd(){return (rng()>>11)*0x1.0p-53;}
int n,Q,L[N],H[N],G[N][N],R[N][N];I B,C0,O[N],P[N];
vector<int> pre[N],post[N],topo;
bitset<N> anc[N],des[N];
bool read(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 I init;if(!(cin>>n>>init>>B)||n<1||n>=N||!B)return false;
 for(int i=0;i<n;i++){double q;I outprice;cin>>q>>O[i]>>P[i]>>outprice;Q+=llround(q*1000);C0+=init*P[i]+O[i]*outprice;}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){double v;cin>>v;G[i][j]=llround(v*1000);}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){double v;cin>>v;R[i][j]=llround(v*1000);}
 int m;cin>>m;for(int k=0;k<m;k++){int i,j;cin>>i>>j;--i;--j;pre[j].push_back(i);post[i].push_back(j);}
 vector<int>d(n);
 for(int i=0;i<n;i++){cin>>L[i]>>H[i];--L[i];--H[i];d[i]=pre[i].size();if(!d[i])topo.push_back(i);}
 for(int k=0;k<n;k++){if(k>=(int)topo.size())return false;int i=topo[k];L[i]=max(L[i],int(anc[i].count()));
   for(int j:post[i]){anc[j]|=anc[i];anc[j].set(i);L[j]=max(L[j],L[i]+1);if(!--d[j])topo.push_back(j);}}
 for(int k=n-1;k>=0;k--){int i=topo[k];H[i]=min(H[i],n-1-int(des[i].count()));
   for(int j:pre[i]){des[j]|=des[i];des[j].set(i);H[j]=min(H[j],H[i]-1);}
   if(L[i]>H[i])return false;
 }
 return bool(cin);
}
struct Val{I c=INF;int g=0,r=0;};
Val eval(const vector<int>&p){
 if((int)p.size()!=n)return {};
 bitset<N>seen;I s=0,c=C0;int g=0,r=0;
 for(int t=0;t<n;t++){int i=p[t];if(i<0||i>=n||seen[i]||L[i]>t||H[i]<t||(anc[i]&~seen).any())return {};
   seen[i]=true;c+=s*P[i];s+=O[i];if(t){g+=G[p[t-1]][i];r+=R[p[t-1]][i];}}
 return {c,g,r};
}
double objective(Val v){
 if(v.c>B)return -1;
 if(Q+100000LL*(n-1)==0)return 100*exp(-double(v.c)/B-v.r/500000.);
 return 100.*(Q+v.g)/(Q+100000LL*(n-1))*exp(-double(v.c)/B-v.r/500000.);
}
vector<int> best;Val bestVal;double bestScore=-1;int improvements=0;
bool retain(vector<int> p){
 Val v=eval(p);double s=objective(v);
 if(s>bestScore+1e-11){best=move(p);bestVal=v;bestScore=s;++improvements;return true;}return false;
}
vector<int> bootstrap(double costWeight,double noise){
 int deg[N],cnt[N]={};bitset<N>seen;vector<int>p;p.reserve(n);
 I remO=accumulate(O,O+n,0LL),remP=accumulate(P,P+n,0LL);
 double q=max(1,Q+70000*(n-1));
 for(int i=0;i<n;i++){deg[i]=pre[i].size();cnt[H[i]]++;}
 for(int t=0;t<n;t++){
   int tight=n-1,count=0;
   for(int h=t;h<n;h++){count+=cnt[h];if(count>=h-t+1){tight=h;break;}}
   int pick=-1;double bv=-1e100;
   for(int j=0;j<n;j++)if(!seen[j]&&!deg[j]&&L[j]<=t&&H[j]<=tight){
      double arc=t?G[p.back()][j]/q-R[p.back()][j]/500000.:0;
      double extra=(double(O[j])*remP-double(P[j])*remO)/B;
      double v=arc-costWeight*extra+noise*(rnd()-.5)/n-1e-9*H[j];
      if(v>bv){bv=v;pick=j;}
   }
   if(pick<0)return {};
   seen[pick]=1;cnt[H[pick]]--;p.push_back(pick);remO-=O[pick];remP-=P[pick];for(int v:post[pick])deg[v]--;
 }
 return p;
}
struct Block{int a,b,len,head,tail,lo,hi;I o=0,p=0;U pred=0;};
struct Region{
 int a,b,m,left,right;vector<Block> v;I constant;int cg,cr;
 vector<I> os,ps,lowerRem;vector<int> len;
 vector<int> startGain,startRisk,endGain,endRisk;vector<vector<int>>gain,risk;
 U total; bool ready=false;
 Region(const vector<int>&orig,vector<int>cuts){
   sort(cuts.begin(),cuts.end());cuts.erase(unique(cuts.begin(),cuts.end()),cuts.end());
   a=cuts.front();b=cuts.back();m=(int)cuts.size()-1;
   if(m<2||m>19||a<0||b>n)return;
   left=a?orig[a-1]:n;right=b<n?orig[b]:n;
   Val full=eval(orig);if(full.c>B)return;
   constant=full.c;cg=full.g;cr=full.r;v.resize(m);
   vector<int> belong(n,-1);
   for(int k=0;k<m;k++){
     Block z;z.a=cuts[k];z.b=cuts[k+1];z.len=z.b-z.a;z.head=orig[z.a];z.tail=orig[z.b-1];z.lo=0;z.hi=n-z.len;
     for(int t=z.a;t<z.b;t++){int i=orig[t];belong[i]=k;z.o+=O[i];z.p+=P[i];z.lo=max(z.lo,L[i]-(t-z.a));z.hi=min(z.hi,H[i]-(t-z.a));}
     if(z.lo>z.hi)return;v[k]=z;
   }
   for(int k=0;k<m;k++)for(int t=v[k].a;t<v[k].b;t++){
     int i=orig[t];for(int j:pre[i])if(belong[j]>=0&&belong[j]!=k)v[k].pred|=U(1)<<belong[j];
   }
   for(int k=0;k<m;k++)for(int h=0;h<k;h++)constant-=v[h].o*v[k].p;
   startGain.resize(m);startRisk.resize(m);endGain.resize(m);endRisk.resize(m);gain.assign(m,vector<int>(m));risk=gain;
   for(int k=0;k<m;k++){
     if(left<n){startGain[k]=G[left][v[k].head];startRisk[k]=R[left][v[k].head];}
     if(right<n){endGain[k]=G[v[k].tail][right];endRisk[k]=R[v[k].tail][right];}
     for(int h=0;h<m;h++){gain[k][h]=G[v[k].tail][v[h].head];risk[k][h]=R[v[k].tail][v[h].head];}
     if(k){cg-=gain[k-1][k];cr-=risk[k-1][k];}
   }
   cg-=startGain[0]+endGain[m-1];cr-=startRisk[0]+endRisk[m-1];
   total=(U(1)<<m)-1;size_t sz=size_t(total)+1;
   os.assign(sz,0);ps.assign(sz,0);len.assign(sz,0);lowerRem.assign(sz,0);
   // Min remaining pair costs: forced precedences incl. transitive ancestry.
   vector<U> pred(m);
   for(int k=0;k<m;k++){pred[k]=v[k].pred;for(int h=0;h<k;h++)if(pred[k]>>h&1)pred[k]|=pred[h];}
   I pair[19][19];
   for(int i=0;i<m;i++)for(int j=0;j<m;j++)
      pair[i][j]=(pred[j]>>i&1)?v[i].o*v[j].p:(pred[i]>>j&1)?v[j].o*v[i].p:min(v[i].o*v[j].p,v[j].o*v[i].p);
   vector<I> minpair(sz,0);
   for(U mask=1;mask<=total;mask++){
      int k=__builtin_ctz(mask);U p=mask&(mask-1);
      os[mask]=os[p]+v[k].o;ps[mask]=ps[p]+v[k].p;len[mask]=len[p]+v[k].len;
      I z=minpair[p];for(U x=p;x;x&=x-1)z+=pair[k][__builtin_ctz(x)];minpair[mask]=z;
   }
   for(U mask=0;mask<=total;mask++)lowerRem[mask]=os[mask]*ps[total^mask]+minpair[total^mask];
   ready=true;
 }
 U choices(U mask)const{
    int t=a+len[mask];U ans=0;
    for(U x=total^mask;x;x&=x-1){int j=__builtin_ctz(x);const auto&z=v[j];if(!(z.pred&~mask)&&z.lo<=t&&t<=z.hi)ans|=U(1)<<j;}
    return ans;
 }
 vector<int> expand(const vector<int>&orig,const vector<int>&orders)const{
   vector<int>out;out.reserve(n);out.insert(out.end(),orig.begin(),orig.begin()+a);
   for(int k:orders)out.insert(out.end(),orig.begin()+v[k].a,orig.begin()+v[k].b);
   out.insert(out.end(),orig.begin()+b,orig.end());return out;
 }
};
long long states=0,transitions=0,exactLabels=0;int scalarRuns=0,exactRuns=0,completeExact=0,cutCycleRuns=0,restrictedImproved=0;

// One-label DP solves the scalar tangent objective on this region if no budget
// label is discarded by its resource test. Generally not exact under budget.
bool scalarDP(const vector<int>&orig,const Region&d,double eta,double Hq){
 const int m=d.m;const U total=d.total;
 const size_t size=(size_t(total)+1)*m;
 vector<double>val(size,-1e100);vector<I>cost(size,INF);vector<int8_t>parent(size,-1);
 auto id=[&](U mask,int j){return size_t(mask)*m+j;};
 auto utility=[&](int g,int r,I c){return double(g)/Hq-double(r)/500000.-eta*double(c)/B;};
 for(U x=d.choices(0);x;x&=x-1){
    int j=__builtin_ctz(x);U mask=U(1)<<j;
    if(d.constant+d.lowerRem[mask]>B)continue;
    size_t k=id(mask,j);cost[k]=0;val[k]=utility(d.startGain[j],d.startRisk[j],0);
 }
 ++scalarRuns;
 for(U mask=1;mask<total;mask++){
    if((mask&1023)==0&&sec()>=deadline)return false;
    U available=d.choices(mask);if(!available)continue;
    for(U y=mask;y;y&=y-1){int i=__builtin_ctz(y);size_t from=id(mask,i);if(cost[from]==INF)continue;++states;
      for(U x=available;x;x&=x-1){
        ++transitions;int j=__builtin_ctz(x);U next=mask|(U(1)<<j);
        I extra=d.os[mask]*d.v[j].p,c=cost[from]+extra;
        if(d.constant+c+d.lowerRem[next]>B)continue;
        double v=val[from]+utility(d.gain[i][j],d.risk[i][j],extra);
        size_t k=id(next,j);if(v>val[k]+1e-14||(abs(v-val[k])<=1e-14&&c<cost[k])){
          val[k]=v;cost[k]=c;parent[k]=i;
        }
      }
    }
 }
 bool changed=false;
 // Compare all complete scalar labels by true objective, not by tangent.
 for(int j=0;j<m;j++)if(cost[id(total,j)]<INF){
   vector<int>o;U mask=total;int h=j;
   while(mask){
     if(h<0||(mask>>h&1)==0){o.clear();break;}
     o.push_back(h);int prev=parent[id(mask,h)];mask^=U(1)<<h;h=prev;
   }
   if((int)o.size()!=m)continue;reverse(o.begin(),o.end());
   changed |= retain(d.expand(orig,o));
 }
 return changed;
}
// Exact nonlinear Pareto label DP, bounded by deadline and memory. If completed,
// optimum over this fixed block partition, not original problem.
struct Label{I c;int g,r,prev;int b;};
bool exactDP(const vector<int>&orig,const Region&d){
 const int m=d.m;if(m>13)return false;U total=d.total;
 vector<vector<int>> ids((size_t(total)+1)*m);
 vector<Label> labels;labels.reserve(300000);bool abort=false;
 auto id=[&](U mask,int j){return size_t(mask)*m+j;};
 auto add=[&](U mask,int j,Label v){
   if(d.constant+v.c+d.lowerRem[mask]>B)return;
   auto &list=ids[id(mask,j)];
   for(int ix:list){auto &z=labels[ix];if(z.c<=v.c&&z.r<=v.r&&z.g>=v.g)return;}
   size_t k=0;
   for(int ix:list){auto &z=labels[ix];if(!(v.c<=z.c&&v.r<=z.r&&v.g>=z.g))list[k++]=ix;}
   list.resize(k);
   if(labels.size()>=1600000){abort=true;return;}
   list.push_back(labels.size());labels.push_back(v);
 };
 ++exactRuns;
 for(U x=d.choices(0);x;x&=x-1){int j=__builtin_ctz(x);add(U(1)<<j,j,{0,d.startGain[j],d.startRisk[j],-1,j});}
 for(U mask=1;mask<total&&!abort;mask++){
    if((mask&63)==0&&sec()>=deadline){abort=true;break;}
    U available=d.choices(mask);if(!available)continue;
    for(U y=mask;y;y&=y-1){int i=__builtin_ctz(y);
      for(int ix:ids[id(mask,i)]){
        Label z=labels[ix];++states;
        for(U x=available;x;x&=x-1){++transitions;int j=__builtin_ctz(x);
           add(mask|(U(1)<<j),j,{z.c+d.os[mask]*d.v[j].p,z.g+d.gain[i][j],z.r+d.risk[i][j],ix,j});
           if(abort)break;
        }
        if(abort)break;
      }
      if(abort)break;
    }
 }
 exactLabels+=labels.size();if(!abort)++completeExact;
 bool changed=false;
 for(int j=0;j<m;j++)for(int ix:ids[id(total,j)]){
   const auto&z=labels[ix];Val v{d.constant+z.c,d.cg+z.g+d.endGain[j],d.cr+z.r+d.endRisk[j]};
   if(objective(v)<=bestScore+1e-11)continue;
   vector<int>order;for(int h=ix;h>=0;h=labels[h].prev)order.push_back(labels[h].b);
   if((int)order.size()!=m)continue;reverse(order.begin(),order.end());changed |= retain(d.expand(orig,order));
 }
 return changed;
}

// Hungarian min implementation on finite real weights. Identity feasible.
// The resulting alternating cycles select interacting cuts, not a path itself.
vector<int> assign(const vector<vector<double>>&w){
 const int k=w.size(); const double big=1e99;
 vector<double>u(k+1),v(k+1),mv(k+1);vector<int>p(k+1),way(k+1),a(k);vector<char>used(k+1);
 for(int i=1;i<=k;i++){
   p[0]=i;fill(mv.begin(),mv.end(),big);fill(used.begin(),used.end(),0);int j0=0;
   do{
     used[j0]=1;int i0=p[j0],j1=0;double delta=big;const auto&row=w[i0-1];
     for(int j=1;j<=k;j++)if(!used[j]){
       double cur=-row[j-1]-u[i0]-v[j];
       if(cur<mv[j]){mv[j]=cur;way[j]=j0;}
       if(mv[j]<delta){delta=mv[j];j1=j;}
     }
     if(!j1)return {};
     for(int j=0;j<=k;j++)if(used[j]){u[p[j]]+=delta;v[j]-=delta;}else mv[j]-=delta;
     j0=j1;
   }while(p[j0]);
   do{int j1=way[j0];p[j0]=p[j1];j0=j1;}while(j0);
 }
 for(int j=1;j<=k;j++)a[p[j]-1]=j-1;
 return a;
}
double edgeV(const vector<int>&p,int i,int j,double q){
 // tail at cut i, head at cut j. Dummy start/end are zero.
 if(i==0||j==n)return 0.;
 int a=p[i-1],b=p[j];
 if(a==b||anc[a][b]||(des[a]&anc[b]).any()||max(L[a],L[b]-1)>min(H[a],H[b]-1))return -1e5;
 return G[a][b]/q-R[a][b]/500000.;
}
vector<vector<int>> matchingCuts(const vector<int>&p,double costPenalty){
 // Include all actual boundaries 0..n. The identity is the original path.
 double q=max(1,Q+bestVal.g);
 vector<I>os(n+1),ps(n+1);
 for(int t=0;t<n;t++){os[t+1]=os[t]+O[p[t]];ps[t+1]=ps[t]+P[p[t]];}
 vector<vector<double>>w(n+1,vector<double>(n+1));
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
   double value=edgeV(p,i,j,q);I cost=0;
   // Unary insertion estimate encourages cycles not too disruptive to billing.
   if(j<n&&i<j)cost=O[p[j]]*(ps[j]-ps[i])-P[p[j]]*(os[j]-os[i]);
   if(j<n&&i>j+1)cost=P[p[j]]*(os[i]-os[j+1])-O[p[j]]*(ps[i]-ps[j+1]);
   if(i==n||j==0||i==0||j==n){/* all dummy boundaries valid only as arc endpoints */}
   if(i==n||j==0){
      // Row n is the last task's tail; col 0 is first task's head.
      // edgeV already handles real endpoints correctly.
   }
   w[i][j]=value-costPenalty*max(0.,double(cost)/B);
 }
 auto a=assign(w);vector<vector<int>>res;vector<char>seen(n+1);
 if(a.empty())return res;
 vector<pair<double,vector<int>>>cycles;
 for(int i=0;i<=n;i++)if(!seen[i]){
   vector<int> c;int j=i;double value=0;
   while(!seen[j]){seen[j]=1;c.push_back(j);value+=w[j][a[j]]-w[j][j];j=a[j];}
   if(c.size()>1)cycles.push_back({value,c});
 }
 sort(cycles.begin(),cycles.end(),[](auto&a,auto&b){return a.first>b.first;});
 for(auto&[value,c]:cycles){
   if(c.size()<=18){auto x=c;x.push_back(0);x.push_back(n);res.push_back(move(x));}
   else {
     for(int k=0;k<(int)c.size();k+=12){
       vector<int>x;for(int j=0;j<14&&j<(int)c.size();j++)x.push_back(c[(j+k)%c.size()]);
       x.push_back(0);x.push_back(n);res.push_back(move(x));
     }
   }
 }
 // Combine multiple disjoint smaller cycles to enable a connected patch.
 vector<int>combined={0,n};int z=0;
 for(auto&p:cycles){
   if(p.second.size()+combined.size()>18){if(combined.size()>5)res.push_back(combined);combined={0,n};}
   if(p.second.size()+combined.size()<=18)combined.insert(combined.end(),p.second.begin(),p.second.end());
   if(++z>25)break;
 }
 if(combined.size()>4)res.push_back(combined);
 return res;
}
vector<int> localCuts(const vector<int>&p,int iteration){
 const int sizes[]={14,24,45,85,160,300,500};int width=min(n,sizes[iteration%7]);
 int k=min(width,8+int(rng()%8));int a=0;
 if(width<n){
   // Alternate random positions and current poor incoming-link priorities.
   if(iteration%3==0){double q=max(1,Q+bestVal.g),worst=1e100;int t=0;
      for(int j=1;j<n;j++)if(rnd()<.22){double v=edgeV(p,j,j,q);if(v<worst){worst=v;t=j;}}
      a=max(0,min(n-width,t-width/2));
   }else a=rng()%(n-width+1);
 }
 int b=a+width;vector<int>cuts={a,b};
 double q=max(1,Q+bestVal.g);
 vector<pair<double,int>> pool;
 for(int i=a+1;i<b;i++){
   double v=edgeV(p,i,i,q)+(.5+rnd())*1./n*0.25;
   // Balance local bad links and dispersed short fragments.
   if(iteration%3==1)v=rnd();
   if(iteration%3==2)v+=abs(double(i-(a+b)/2))/max(1,width)*.2/n;
   pool.push_back({v,i});
 }
 sort(pool.begin(),pool.end());
 for(int j=0;j<k-1&&j<(int)pool.size();j++)cuts.push_back(pool[j].second);
 return cuts;
}
bool testCuts(vector<int>cuts,int mode,double eta){
 if(sec()>=deadline)return false;
 vector<int>orig=best;sort(cuts.begin(),cuts.end());cuts.erase(unique(cuts.begin(),cuts.end()),cuts.end());
 if(cuts.size()<3||cuts.size()>20)return false;
 Region d(orig,cuts);if(!d.ready)return false;
 bool changed=false;
 double q=max(1,Q+bestVal.g);
 if(mode==1&&d.m<=12)changed=exactDP(orig,d);
 else changed=scalarDP(orig,d,eta,q);
 if(changed)++restrictedImproved;
 return changed;
}
int run(int argc,char**argv){
 if(argc>2)deadline=min(4.04,max(.03,atof(argv[2])));
 if(argc>3)rng.seed(strtoull(argv[3],nullptr,10));
 if(!read())return 2;
 if(argc>4&&string(argv[4])!="-"){
   ifstream f(argv[4]);vector<int>p;int i;while(f>>i)p.push_back(i-1);retain(move(p));
 }
 if(best.empty()){
   double boot=min(deadline*.20,.30);
   for(int k=0;k<80&&sec()<boot;k++){double eta=k<4?pow(3.,k):pow(50.,rnd());retain(bootstrap(eta,k<4?0.:rnd()*.35));}
   while(best.empty()&&sec()<deadline*.4)retain(bootstrap(pow(200.,rnd()),rnd()*.8));
 }
 if(best.empty())return 3;
 double initial=bestScore;
 int iterations=0,matchingEpochs=0;
 // Every epoch converts global assignment improvement cycles into exact block
 // reorder requests; local full-subset regions handle residual contradictions.
 while(sec()<deadline-.02){
    if((iterations==0||iterations%32==0)&&n>=30&&sec()+.07<deadline){
      vector<int>prev=best;auto cycles=matchingCuts(prev,(matchingEpochs++%3==0)?.6:(matchingEpochs%3==1)?1.4:0.15);
      for(auto cuts:cycles){
        if(sec()+.015>deadline)break;
        ++cutCycleRuns;
        // A cut is a position; after a change, ordering of tasks changes but
        // cut positions remain legal requests. Recompute cycles at next epoch.
        testCuts(move(cuts),0,1.);
        if(best!=prev)break;
      }
    }
    if(sec()+.015>=deadline)break;
    auto cuts=localCuts(best,iterations);
    int mode=(iterations%4==0)?1:0;
    double eta=1.;
    if(double(B-bestVal.c)/B<.008)eta=iterations%3==0?4.:iterations%3==1?12.:32.;
    testCuts(move(cuts),mode,eta);
    ++iterations;
    if(n<=2)break;
 }
 if(eval(best).c>B)return 4;
 for(int t=0;t<n;t++)cout<<best[t]+1<<(t+1==n?'\n':' ');
 cerr<<setprecision(12)<<"BlockDP initial="<<initial<<" final="<<bestScore
     <<" improves="<<improvements-1<<" scalar="<<scalarRuns<<" exact="<<exactRuns
     <<" exactComplete="<<completeExact<<" labels="<<exactLabels<<" states="<<states<<" transitions="<<transitions
     <<" matchingEpochs="<<matchingEpochs<<" matchingCuts="<<cutCycleRuns<<" iterations="<<iterations<<" sec="<<sec()<<'\n';
 return 0;
}
}
int main(int argc,char**argv){try{return astra_blockdp::run(argc,argv);}catch(const exception&e){cerr<<e.what()<<'\n';return 2;}}
