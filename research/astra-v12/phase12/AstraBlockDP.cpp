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
 long long checks=0;
 auto add=[&](U mask,int j,Label v){
   if((++checks&255)==0&&sec()>=deadline){abort=true;return;}
   if(d.constant+v.c+d.lowerRem[mask]>B)return;
   auto &list=ids[id(mask,j)];
   for(int ix:list){if((++checks&4095)==0&&sec()>=deadline){abort=true;return;}auto &z=labels[ix];if(z.c<=v.c&&z.r<=v.r&&z.g>=v.g)return;}
   size_t k=0;
   for(int ix:list){if((++checks&4095)==0&&sec()>=deadline){abort=true;return;}auto &z=labels[ix];if(!(v.c<=z.c&&v.r<=z.r&&v.g>=z.g))list[k++]=ix;}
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
 exactLabels+=labels.size();if(abort)return false;++completeExact;
 bool changed=false;
 for(int j=0;j<m;j++)for(int ix:ids[id(total,j)]){
   const auto&z=labels[ix];Val v{d.constant+z.c,d.cg+z.g+d.endGain[j],d.cr+z.r+d.endRisk[j]};
   if(objective(v)<=bestScore+1e-11)continue;
   vector<int>order;for(int h=ix;h>=0;h=labels[h].prev)order.push_back(labels[h].b);
   if((int)order.size()!=m)continue;reverse(order.begin(),order.end());changed |= retain(d.expand(orig,order));
 }
 return changed;
}


// Remove k short oriented fragments and interleave them with one fixed
// backbone. This full state graph allows each fragment to move to any
// compatible position, unlike whole-partition reorder.
long long insertionRuns=0,insertionImproved=0,insertionStates=0;
double insertionLinearBest=-1e100;bool insertionFinished=false;
bool insertionDP(const vector<int>&orig,vector<pair<int,int>>ranges,double eta){
 insertionLinearBest=-1e100;insertionFinished=false;
 const int k=ranges.size();if(k<2||k>13)return false;
 sort(ranges.begin(),ranges.end());
 vector<int>belong(n,-1),bb,bbRank(n,-1);vector<Block>f(k);
 int prev=0;
 I constant=C0;const double Hq=max(1,Q+bestVal.g);
 vector<int> innerG(k),innerR(k),needBB(k);
 for(int j=0;j<k;j++){
    auto [a,b]=ranges[j];if(a<prev||a<0||b>n||a>=b)return false;prev=b;
    Block z;z.a=a;z.b=b;z.len=b-a;z.head=orig[a];z.tail=orig[b-1];z.lo=0;z.hi=n-z.len;
    I prefix=0;
    for(int t=a;t<b;t++){
       int i=orig[t];belong[i]=j;
       z.o+=O[i];z.p+=P[i];constant+=prefix*P[i];prefix+=O[i];
       z.lo=max(z.lo,L[i]-(t-a));z.hi=min(z.hi,H[i]-(t-a));
       if(t>a){innerG[j]+=G[orig[t-1]][i];innerR[j]+=R[orig[t-1]][i];}
    }
    if(z.lo>z.hi)return false;f[j]=z;
 }
 for(int i:orig)if(belong[i]<0){bbRank[i]=bb.size();bb.push_back(i);}
 const int m=bb.size();
 vector<U> bbNeed(m,0);
 for(int j=0;j<k;j++)for(int t=f[j].a;t<f[j].b;t++){
    int i=orig[t];
    for(int x:pre[i]){
       if(belong[x]>=0&&belong[x]!=j)f[j].pred|=U(1)<<belong[x];
       else if(belong[x]<0)needBB[j]=max(needBB[j],bbRank[x]+1);
    }
 }
 for(int t=0;t<m;t++)for(int x:pre[bb[t]])if(belong[x]>=0)bbNeed[t]|=U(1)<<belong[x];
 vector<I> bo(m+1),bp(m+1);
 for(int t=0;t<m;t++){constant+=bo[t]*P[bb[t]];bo[t+1]=bo[t]+O[bb[t]];bp[t+1]=bp[t]+P[bb[t]];}
 const U S=U(1)<<k,all=S-1;const int D=k+1;
 vector<I> so(S),sp(S),sm(S);
 vector<int> sl(S);
 I pair[13][13];
 for(int i=0;i<k;i++)for(int j=0;j<k;j++)
     pair[i][j]=(f[j].pred>>i&1)?f[i].o*f[j].p:(f[i].pred>>j&1)?f[j].o*f[i].p:min(f[i].o*f[j].p,f[j].o*f[i].p);
 for(U mask=1;mask<S;mask++){
    int j=__builtin_ctz(mask);U p=mask&(mask-1);so[mask]=so[p]+f[j].o;sp[mask]=sp[p]+f[j].p;sl[mask]=sl[p]+f[j].len;
    I v=sm[p];for(U x=p;x;x&=x-1)v+=pair[j][__builtin_ctz(x)];sm[mask]=v;
 }
 // Remaining costs involving future backbone tasks. Actual pair directions
 // already chosen by a prefix are exact; other pairs may take min direction.
 vector<vector<I>> suffix(k,vector<I>(m+1));
 for(int j=0;j<k;j++)for(int t=m-1;t>=0;t--)
     suffix[j][t]=suffix[j][t+1]+min(f[j].o*P[bb[t]],O[bb[t]]*f[j].p);
 vector<I> lower((size_t(m)+1)*S);
 for(int t=0;t<=m;t++){
    I* p=lower.data()+size_t(t)*S;
    for(U mask=1;mask<S;mask++){int j=__builtin_ctz(mask);p[mask]=p[mask&(mask-1)]+suffix[j][t];}

 }
 auto lb=[&](int t,U mask)->I{
    U r=all^mask;
    return bo[t]*sp[r]+so[mask]*(bp[m]-bp[t]+sp[r])+sm[r]+lower[size_t(t)*S+r];
 };
 size_t zsize=size_t(S)*D, psize=(size_t(m)+1)*zsize;
 if(psize>130000000||sec()>=deadline-.015)return false;
 vector<int8_t>parent(psize,-1);
 vector<double>val(zsize,-1e100),nextV(zsize,-1e100);
 vector<I>cost(zsize,INF),nextC(zsize,INF);
 val[k]=0;cost[k]=0;
 auto idx=[&](U mask,int last){return size_t(mask)*D+last;};
 auto Pidx=[&](int t,U mask,int last){return size_t(t)*zsize+idx(mask,last);};
 auto util=[&](int g,int r,I c){return double(g)/Hq-double(r)/500000.-eta*double(c)/B;};
 auto arcV=[&](int x,int y){return x>=0?util(G[x][y],R[x][y],0):0.;};
 ++insertionRuns;
 for(int t=0;t<=m;t++){
   if(sec()>=deadline-.004)return false;
   for(U mask=0;mask<S;mask++){
      if((mask&127)==0&&sec()>=deadline-.004)return false;
      int time=t+sl[mask];
      U avail=0;
      for(U x=all^mask;x;x&=x-1){
         int j=__builtin_ctz(x);const auto&f0=f[j];
         if(!(f0.pred&~mask)&&t>=needBB[j]&&f0.lo<=time&&time<=f0.hi)avail|=U(1)<<j;
      }
      bool bbok=t<m&&!(bbNeed[t]&~mask)&&L[bb[t]]<=time&&time<=H[bb[t]];
      if(!bbok&&!avail)continue;
      U lastMask=mask|(U(1)<<k);
      I addC[13],lowerC[13];double addV[13];
      for(U x=avail;x;x&=x-1){int j=__builtin_ctz(x);addC[j]=(bo[t]+so[mask])*f[j].p;addV[j]=util(innerG[j],innerR[j],addC[j]);lowerC[j]=B-constant-lb(t,mask|(U(1)<<j));}
      I bbadd=bbok?so[mask]*P[bb[t]]:0,bblim=bbok?B-constant-lb(t+1,mask):0;
      size_t bnext=idx(mask,k);
      for(U y=lastMask;y;y&=y-1){
         int h=__builtin_ctz(y);size_t from=idx(mask,h);
         I c=cost[from];if(c==INF)continue;
         ++insertionStates;int tail=h==k?(t?bb[t-1]:-1):f[h].tail;
         double v=val[from];
         if(bbok&&c+bbadd<=bblim){
            double nv=v+arcV(tail,bb[t])-eta*double(bbadd)/B;
            if(nv>nextV[bnext]+1e-14||(abs(nv-nextV[bnext])<=1e-14&&c+bbadd<nextC[bnext])){
              nextV[bnext]=nv;nextC[bnext]=c+bbadd;parent[Pidx(t+1,mask,k)]=h;
            }
         }
         for(U x=avail;x;x&=x-1){
           int j=__builtin_ctz(x);I nc=c+addC[j];if(nc>lowerC[j])continue;
           U nx=mask|(U(1)<<j);size_t to=idx(nx,j);
           double nv=v+arcV(tail,f[j].head)+addV[j];
           if(nv>val[to]+1e-14||(abs(nv-val[to])<=1e-14&&nc<cost[to])){
              val[to]=nv;cost[to]=nc;parent[Pidx(t,nx,j)]=h;
           }
         }
      }
   }
   if(t==m)break;
   swap(val,nextV);swap(cost,nextC);fill(nextV.begin(),nextV.end(),-1e100);fill(nextC.begin(),nextC.end(),INF);
 }
 bool changed=false;insertionFinished=true;
 for(int h=0;h<=k;h++)if(cost[idx(all,h)]!=INF){
   insertionLinearBest=max(insertionLinearBest,val[idx(all,h)]-eta*double(constant)/B);
   int t=m,last=h;U mask=all;vector<int>out;out.reserve(n);
   while(t||mask){
      int prevlast=parent[Pidx(t,mask,last)];if(prevlast<0){out.clear();break;}
      if(last==k){if(!t){out.clear();break;}out.push_back(bb[--t]);}
      else {if(!(mask>>last&1)){out.clear();break;}
        for(int z=f[last].b-1;z>=f[last].a;z--)out.push_back(orig[z]);
        mask^=U(1)<<last;
      }
      last=prevlast;
   }
   if((int)out.size()==n){reverse(out.begin(),out.end());Val v=eval(out);
      // This identity is essential: DP cross billing exactly telescopes.
      if(v.c!=constant+cost[idx(all,h)])throw runtime_error("insertion billing identity failure");
      changed|=retain(move(out));
   }
 }
 if(changed)++insertionImproved;
 return changed;
}
vector<pair<int,int>> selectFragments(const vector<int>&p,int iteration,const vector<int>&hints={}){
 int k=n>380?8:n>180?9:10;
 k=min(k,n);if(iteration%6==0)k=max(3,k-2);
 double q=max(1,Q+bestVal.g);
 const int widths[]={16,35,75,160,500};int width=min(n,widths[iteration%5]),a=0;
 if(width<n){int center=rng()%n;a=max(0,min(n-width,center-width/2));}
 if(!hints.empty()){a=0;width=n;}
 if(width<k)k=width;
 vector<pair<double,int>>rank;rank.reserve(width);
 vector<char>hit(n,0);
 for(int t:hints){if(t>=0&&t<n)hit[t]=1;if(t>0&&t<=n)hit[t-1]=1;}
 for(int t=a;t<a+width;t++){
    double v=0.;
    if(t)v+=double(G[p[t-1]][p[t]])/q-R[p[t-1]][p[t]]/500000.;
    if(t+1<n)v+=double(G[p[t]][p[t+1]])/q-R[p[t]][p[t+1]]/500000.;
    if(iteration%3==1)v=rnd();
    else v+=rnd()*.6/n;
    if(hit[t])v-=10.;
    rank.push_back({v,t});
 }
 sort(rank.begin(),rank.end());
 vector<pair<int,int>>res;vector<char>used(n,0);
 for(auto [v,t]:rank){
    if(used[t])continue;
    int b=t+1;
    if(iteration%7==0&&b<n&&!used[b]&&rnd()<.5){++b;}
    for(int z=t;z<b;z++)used[z]=1;
    res.push_back({t,b});if((int)res.size()==k)break;
 }
 return res;
}


// Window-frontier full subset graph for many removed singletons. Unlike the
// dense k-bit graph, only selected tasks with windows covering the current
// position can vary in membership. Expired selected tasks must be present,
// unreleased ones absent. Choose k<=64 with max active width w<=12.
using Mask64=uint64_t;
struct SKey{Mask64 mask;int last;bool operator==(const SKey&o)const{return mask==o.mask&&last==o.last;}};
struct SH{size_t operator()(SKey x)const{uint64_t h=x.mask^(uint64_t(x.last+1)*0x9e3779b97f4a7c15ULL);h^=h>>30;h*=0xbf58476d1ce4e5b9ULL;h^=h>>27;h*=0x94d049bb133111ebULL;return h^(h>>31);}};
struct SLabel{Mask64 mask;I c;double v;int last,trace;};
struct STrace{int item,prev;};
long long sparseRuns=0,sparseImproved=0,sparseStates=0,sparseAborts=0,maxSelected=0,maxSparseLayer=0;
double sparseLinearBest=-1e100;bool sparseFinished=false;
vector<int> sparseSelect(const vector<int>&p,int iteration,const vector<int>&hints={}){
 int w=9+(iteration%4);if(n<=80)w=10;
 int maxk=min(64,n);
 int count[N]={};vector<char>hit(n);
 for(int t:hints){if(t>=0&&t<n)hit[t]=1;if(t>0&&t<=n)hit[t-1]=1;}
 vector<pair<double,int>>rank;double q=max(1,Q+bestVal.g);
 for(int t=0;t<n;t++){
    int i=p[t];double v=0;
    if(t)v+=double(G[p[t-1]][i])/q-R[p[t-1]][i]/500000.;
    if(t+1<n)v+=double(G[i][p[t+1]])/q-R[i][p[t+1]]/500000.;
    if(iteration%5==1)v=rnd()/n;
    else if(iteration%5==2)v+=(H[i]-L[i]+1.)/(n*n);
    else v+=rnd()/n;
    if(hit[t])v-=10;
    rank.push_back({v,t});
 }
 sort(rank.begin(),rank.end());vector<int>selected;
 for(auto [v,t]:rank){
    int i=p[t];bool ok=true;
    for(int j=L[i];j<=H[i];j++)if(count[j]>=w){ok=false;break;}
    if(!ok)continue;
    selected.push_back(i);
    for(int j=L[i];j<=H[i];j++)++count[j];
    if((int)selected.size()==maxk)break;
 }
 return selected;
}
bool sparseInsertion(const vector<int>&orig,const vector<int>&selected,double eta){
 sparseLinearBest=-1e100;sparseFinished=false;
 int k=selected.size();if(k<2||k>64)return false;
 int sid[N],rank[N];fill(sid,sid+n,-1);fill(rank,rank+n,-1);
 for(int j=0;j<k;j++)sid[selected[j]]=j;
 vector<int>bb;for(int i:orig)if(sid[i]<0){rank[i]=bb.size();bb.push_back(i);}
 int m=bb.size(),chunks=(k+7)/8;
 Mask64 all=k==64?~Mask64(0):(Mask64(1)<<k)-1;
 vector<Mask64>pred(k),bbNeed(m),open(n),must(n+1);vector<int>needBB(k),latest(m+1,n);
 for(int j=0;j<k;j++){
    int i=selected[j];
    for(int h:pre[i])if(sid[h]>=0)pred[j]|=Mask64(1)<<sid[h];else needBB[j]=max(needBB[j],rank[h]+1);
    for(int p=L[i];p<=H[i];p++)open[p]|=Mask64(1)<<j;
    must[H[i]+1]|=Mask64(1)<<j;
 }
 for(int p=1;p<=n;p++)must[p]|=must[p-1];
 for(int t=0;t<m;t++)for(int h:pre[bb[t]])if(sid[h]>=0)bbNeed[t]|=Mask64(1)<<sid[h];
 for(int t=m-1;t>=0;t--)latest[t]=min(H[bb[t]],latest[t+1]-1);
 // Split true bill into fixed backbone pair costs + unavoidable min
 // direction fees + nonnegative excess. Each dynamic transition pays only
 // new excess; budget test base+prefixExcess<=B is safe for all suffixes.
 I base=C0,s=0;for(int i:bb){base+=s*P[i];s+=O[i];}
 auto mini=[&](int a,int b)->I{
   if(anc[b][a])return O[a]*P[b];
   if(anc[a][b])return O[b]*P[a];
   return min(O[a]*P[b],O[b]*P[a]);
 };
 vector<I>fee(size_t(k+m)*k);
 vector<vector<I>>prefix(k,vector<I>(m+1));
 for(int j=0;j<k;j++){
   int b=selected[j];
   for(int i=0;i<k;i++)if(i!=j){int a=selected[i];I mn=mini(a,b);if(i<j)base+=mn;fee[size_t(j)*k+i]=O[a]*P[b]-mn;}
   for(int t=0;t<m;t++){
      int a=bb[t];I mn=mini(a,b);base+=mn;
      prefix[j][t+1]=prefix[j][t]+O[a]*P[b]-mn;
      fee[size_t(k+t)*k+j]=O[b]*P[a]-mn;
   }
 }
 if(base>B)return false;
 vector<I>lookup(size_t(k+m)*chunks*256);
 for(int j=0;j<k+m;j++)for(int c=0;c<chunks;c++){
   I* ar=lookup.data()+(size_t(j)*chunks+c)*256;
   for(int u=1;u<256;u++){
      int h=c*8+__builtin_ctz(unsigned(u));ar[u]=ar[u&(u-1)]+(h<k?fee[size_t(j)*k+h]:0);
   }
 }
 auto charge=[&](int j,Mask64 mask)->I{
    const I*ar=lookup.data()+size_t(j)*chunks*256;I z=0;
    for(int c=0;c<chunks;c++){z+=ar[mask&255];mask>>=8;ar+=256;}
    return z;
 };
 if(sec()>deadline-.02)return false;
 const double Hq=max(1,Q+bestVal.g);
 auto w=[&](int x,int y,I c){return (x<0?0.:double(G[x][y])/Hq-R[x][y]/500000.)-eta*double(c)/B;};
 vector<SLabel> cur={{0,0,0.,-1,-1}},next;
 unordered_map<SKey,int,SH> index;index.max_load_factor(.75);
 vector<STrace>trace;trace.reserve(50000);
 ++sparseRuns;maxSelected=max<long long>(maxSelected,k);
 long long check=0;
 for(int p=0;p<n;p++){
   if(sec()>deadline-.009){++sparseAborts;return false;}
   next.clear();index.clear();index.reserve(min<size_t>(180000,cur.size()*2+32));
   auto offer=[&](Mask64 mask,int last,I c,double v,int par,int t_after){
      if(c>B-base||(must[p+1]&~mask)||t_after>m||(t_after<m&&p+1>latest[t_after]))return;
      if((++check&1023)==0&&sec()>deadline-.008)return;
      SKey key{mask,last};auto [it,ins]=index.emplace(key,next.size());
      if(ins)next.push_back({mask,c,v,last,par});
      else {auto&z=next[it->second];if(v>z.v+1e-14||(abs(z.v-v)<=1e-14&&c<z.c)){z.c=c;z.v=v;z.trace=par;}}
   };
   for(auto &z:cur){
      ++sparseStates;int t=p-__builtin_popcountll(z.mask);if(t<0||t>m)continue;
      if(t<m&&!(bbNeed[t]&~z.mask)&&L[bb[t]]<=p&&p<=H[bb[t]]){
        I c=charge(k+t,z.mask);if(c<0)throw runtime_error("invalid excess direction");
        offer(z.mask,bb[t],z.c+c,z.v+w(z.last,bb[t],c),z.trace,t+1);
      }
      for(Mask64 mask=open[p]&~z.mask;mask;mask&=mask-1){
        int j=__builtin_ctzll(mask);if((pred[j]&~z.mask)||t<needBB[j])continue;
        I c=prefix[j][t]+charge(j,z.mask);if(c<0)throw runtime_error("invalid selected excess");
        offer(z.mask|(Mask64(1)<<j),selected[j],z.c+c,z.v+w(z.last,selected[j],c),z.trace,t);
      }
      if(next.size()>180000||trace.size()>10000000||((sparseStates&1023)==0&&sec()>deadline-.008)){++sparseAborts;return false;}
   }
   if(next.empty())return false;
   maxSparseLayer=max<long long>(maxSparseLayer,next.size());
   if(trace.size()+next.size()>10000000){++sparseAborts;return false;}
   for(auto &z:next){int ix=trace.size();trace.push_back({z.last,z.trace});z.trace=ix;}
   cur.swap(next);
 }
 bool changed=false;sparseFinished=true;
 // cur labels contain one complete scalar solution for each terminal item.
 for(auto&z:cur)if(z.mask==all){
    sparseLinearBest=max(sparseLinearBest,z.v-eta*double(base)/B);
    vector<int>p;for(int h=z.trace;h>=0;h=trace[h].prev)p.push_back(trace[h].item);
    if((int)p.size()!=n)continue;reverse(p.begin(),p.end());
    Val v=eval(p);if(v.c!=base+z.c)throw runtime_error("sparse frontier bill identity failure");
    changed|=retain(move(p));
 }
 if(changed)++sparseImproved;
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
 int modeMain=argc>5?atoi(argv[5]):0;
 // Every epoch converts global assignment improvement cycles into exact block
 // reorder requests; local full-subset regions handle residual contradictions.
 while(sec()<deadline-.02){

    if((iterations==0||iterations%32==0)&&n>=30&&sec()+.09<deadline){
      vector<int>prev=best;auto cycles=matchingCuts(prev,(matchingEpochs++%3==0)?.6:(matchingEpochs%3==1)?1.4:0.15);
      int attempts=0;
      for(auto cuts:cycles){
        if(sec()+.025>deadline||attempts++>=8)break;
        ++cutCycleRuns;
        if(modeMain==3||(modeMain==0&&attempts%3==0)){
           auto selected=sparseSelect(best,iterations+attempts,cuts);vector<int>orig=best;sparseInsertion(orig,selected,1.);
        }else if(modeMain==2||(modeMain==0&&attempts%2)){
           auto fragments=selectFragments(best,iterations+attempts,cuts);
           vector<int>orig=best;insertionDP(orig,move(fragments),1.);
        }else testCuts(move(cuts),0,1.);
        if(best!=prev)break;
      }
    }
    if(sec()+.025>=deadline)break;
    double eta=1.;
    if(double(B-bestVal.c)/B<.008)eta=iterations%3==0?4.:iterations%3==1?12.:32.;
    if(modeMain==3||(modeMain==0&&iterations%3!=0&&n>=18)){
       auto selected=sparseSelect(best,iterations);vector<int>orig=best;sparseInsertion(orig,selected,eta);
    }else if(modeMain==2){
       auto fragments=selectFragments(best,iterations);
       // insertionDP takes orig by const&; retain may mutate best. Use snapshot.
       vector<int>orig=best;insertionDP(orig,move(fragments),eta);
    } else {
       auto cuts=localCuts(best,iterations);int mode=(iterations%4==0)?1:0;
       testCuts(move(cuts),mode,eta);
    }
    ++iterations;
    if(n<=2)break;
 }
 if(eval(best).c>B)return 4;
 for(int t=0;t<n;t++)cout<<best[t]+1<<(t+1==n?'\n':' ');
 cerr<<setprecision(12)<<"BlockDP initial="<<initial<<" final="<<bestScore
     <<" improves="<<improvements-1<<" scalar="<<scalarRuns<<" exact="<<exactRuns
     <<" exactComplete="<<completeExact<<" labels="<<exactLabels<<" states="<<states<<" transitions="<<transitions
     <<" insertionRuns="<<insertionRuns<<" insertionImproved="<<insertionImproved<<" insertionStates="<<insertionStates
     <<" sparseRuns="<<sparseRuns<<" sparseImproved="<<sparseImproved<<" sparseStates="<<sparseStates<<" sparseAborts="<<sparseAborts<<" maxSelected="<<maxSelected<<" maxSparseLayer="<<maxSparseLayer
     <<" matchingEpochs="<<matchingEpochs<<" matchingCuts="<<cutCycleRuns<<" iterations="<<iterations<<" sec="<<sec()<<'\n';
 return 0;
}
}
int main(int argc,char**argv){try{return astra_blockdp::run(argc,argv);}catch(const exception&e){cerr<<e.what()<<'\n';return 2;}}
