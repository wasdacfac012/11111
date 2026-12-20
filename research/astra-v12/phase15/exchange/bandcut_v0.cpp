// Infeasible path disjunction + incremental LAP inside a variable interval.
// Requires the V11 input and V12 assignment helper only.
#include "eject_base.hpp"
namespace band {
using namespace eject;
constexpr int MaxBand=241;
using ll=long long;
constexpr ll infv=1LL<<60;
using i128=__int128;
struct Match{int mate[MaxBand],own[MaxBand];ll a[MaxBand],b[MaxBand],obj;};
bool banned[MaxBand][MaxBand],fixed[MaxBand],done[MaxBand];
ll w[MaxBand][MaxBand],red[MaxBand][MaxBand],D[MaxBand],reg[MaxBand][MaxBand];
int previous[MaxBand],mark[MaxBand],L[MaxBand+1],R[MaxBand+1],N1;
int m,l0,r0,hardLimit=3200;long long Hh,cut;
int nodes,depthcap,gen,cyclesCut,conflicts,validpaths;
long long totalVisited=0,totalvalid=0,solved=0,tried=0,changed=0,noscan=0,allcycles=0,alldom=0;
bool stopped,foundbetter;double stopat;
Seq interest; Sol local;
bool augment(Match &f,int s0){
  for(int i=0;i<=m;i++){D[i]=infv;done[i]=false;}
  int x=s0;ll d=0,lim=f.obj-cut;
  while(true){
    int bestx=-1;ll bestd=lim;
    for(int y=0;y<=m;y++)if(!done[y]&&!fixed[y]){
      int j=f.mate[y];if(!banned[x][j]){
        ll z=d+f.a[x]+f.b[j]-w[x][j];
        if(z<D[y])D[y]=z,previous[y]=x;
      }
      if(D[y]<bestd)bestd=D[y],bestx=y;
    }
    if(bestx==-1)return false;
    d=bestd;x=bestx;if(x==s0)break;
    done[x]=true;
  }
  f.obj-=d;
  f.a[s0]-=d;
  for(int y=0;y<=m;y++)if(done[y]){ll d1=d-D[y];f.a[y]-=d1;f.b[f.mate[y]]+=d1;}
  int last=f.mate[s0]; x=s0;
  do{int r=previous[x];int z=f.mate[r];f.mate[r]=last;f.own[last]=r;last=z;x=r;}while(x!=s0);
  return true;
}
// Structural disjunction consisting of the shortest detected infeasible path
// or a subtour. Empty list means the entire invalid path is already forced.
int cutset(Match& f,int*out){
  int sz=m+2,kind=0;
  auto save=[&](const int*a,int l,int r,int type){
    int x=0;for(int h=l;h<r;h++)if(!fixed[a[h]])++x;
    if(x>=sz)return;
    kind=type;sz=0;for(int h=l;h<r;h++)if(!fixed[a[h]])out[sz++]=a[h];
  };
  ++gen;
  int chain[MaxBand*2+2],act[MaxBand+1];
  for(int h=0;h<=m;h++){
    if(mark[h]==gen)continue;
    int len=0,j=h;
    do{
      chain[len++]=j;mark[j]=gen;
      j=f.mate[j]+1;if(j>m)j=0;
    }while(j!=h);
    if(h!=0)save(chain,0,len,1);
    if(sz==0)return 0;
    int scan=len;
    if(h==0)chain[scan++]=m+1;
    else{copy_n(chain,len,chain+len);scan=2*len-1;}
    int arglo=0,arghi=0;
    for(int t=0;t<scan;t++){
      int a=chain[t];
      if(L[a]-t>L[chain[arglo]]-arglo)arglo=t;
      if(R[a]-t<R[chain[arghi]]-arghi)arghi=t;
      if(L[chain[arglo]]-arglo>R[a]-t&&t-arglo<len)save(chain,arglo,t,2);
      if(R[chain[arghi]]-arghi<L[a]-t&&t-arghi<len)save(chain,arghi,t,2);
      if(sz==0)return 0;
    }
    if(h==0&&edges){
      for(int k=1;k<len;k++)act[chain[k]]=k;
      for(int k=1;k<len;k++){
        int id=order[l0+chain[k]-1];
        for(int b:pre[id]){
          int q=pos[b]+1-l0;
          if(q>=1&&q<=m&&mark[q]==gen&&act[q]>k)save(chain,k,act[q],2);
        }
      }
    }
  }
  if(kind==1)++cyclesCut;else if(kind==2)++conflicts;
  if(kind)return sz;
  ++validpaths;
  Seq z=order;
  int i=0;
  for(int k=0;k<m;k++){int j=f.mate[i];z[l0+k]=order[l0+j];i=j+1;}
  Sol y=eval(z);
  if(y.bill<=capB&&utility(y)>utility(local)+1.e-14L){interest=z;local=y;foundbetter=true;return 0;}
  int a=0;for(i=0;i<=m;i++)if(!fixed[i])out[a++]=i;
  return a;
}
void branch(Match &x,int depth){
  if(x.obj<=cut||foundbetter||stopped)return;
  if(++nodes>hardLimit||depth>400||((nodes&255)==0&&sec()>stopat)){stopped=true;return;}
  depthcap=max(depthcap,depth);
  int list[MaxBand+2];
  int z=cutset(x,list);if(z<=0)return;
  // Incumbent disagreement is a natural first choice for repair.
  stable_partition(list,list+z,[&](int i){return x.mate[i]!=i;});
  int t=0;
  for(;t<z&&!stopped&&!foundbetter;++t){
    int a=list[t],b=x.mate[a];
    Match y=x;banned[a][b]=true;
    if(augment(y,a))branch(y,depth+1);
    banned[a][b]=false;fixed[a]=true;
  }
  for(int i=0;i<t;i++)fixed[list[i]]=false;
}
ll ff(int i,int j){return i128(job[order[l0+i]].tok)*job[order[l0+j]].fee;}
void window(int begin,int end){
  nodes=depthcap=cyclesCut=conflicts=validpaths=0;stopped=foundbetter=false;
  l0=begin;r0=end;m=r0-l0;Hh=max(1,Q+base.arcs.gain);
  local=base;interest=order;
  auto mat=make_shared<astra_inc::Matrix>(m+1);
  L[0]=R[0]=-1;L[m+1]=R[m+1]=m;
  for(int i=0;i<m;i++){int a=order[l0+i];L[i+1]=max(Lo[a]-l0,0);R[i+1]=min(Hi[a]-l0,m-1);}
  ll R0=0;cut=0;
  for(int i=0;i<m;i++)for(int j=0;j<m;j++){
    reg[i][j]=max(0LL,ff(i,j)-ff(j,i));if(i<j)R0+=reg[i][j];
  }
  for(int i=0;i<=m;i++){
    fixed[i]=false;
    for(int j=0;j<=m;j++){
      int x=u[l0+i],y=v[l0+j];
      if(!allowed(x,y)||L[i]+1>R[j+1]||R[i]+1<L[j+1]||(i==0&&j==m)){banned[i][j]=true;continue;}
      banned[i][j]=false;
      ll a=500000LL*arc[x][y].gain-Hh*arc[x][y].risk;
      if(i==j)cut+=a;
      if(!flat&&i>0&&j<m){
        int s=i-1;
        ll sum=2*reg[s][j];
        for(int k=0;k<m;k++)if(k!=j&&k!=s)
          sum+=min(reg[s][k]+reg[j][k],reg[k][s]+reg[k][j]);
        i128 delta=i128(sum)*Hh*500000/(4*capB);
        if(delta>10000000000000LL){banned[i][j]=true;continue;}
        a-=(ll)delta;
      }
      (*mat)(i,j)=w[i][j]=a;
    }
  }
  cut-=(ll)((i128(R0)*Hh*500000+capB-1)/capB);
  astra_inc::Assignment ap;
  if(!ap.solve(mat)){stopped=true;return;}
  Match f{};f.obj=ap.score;
  for(int i=0;i<=m;i++){f.a[i]=ap.u[i];f.b[i]=ap.v[i];f.mate[i]=ap.mate[i];f.own[i]=ap.owner[i];}
  ++tried;if(f.obj<=cut)++noscan;
  branch(f,0);
  totalVisited+=nodes;totalvalid+=validpaths;allcycles+=cyclesCut;alldom+=conflicts;
  if(foundbetter){order=interest;base=local;++changed;prep();}
  if(!stopped&&!foundbetter)++solved;
}
void solve3(double t){
  prep();stopat=t;
  int sizes[]={30,47,73,95,144,200,240};int round=0;
  while(sec()<t&&round<3){
    for(int size:sizes){
      int width=min(size,n);hardLimit=round==0?2700:round==1?13000:30000;
      for(int L=0;L+width<=n&&sec()<t;L+=max(1,width/3))window(L,L+width);
      if(width==n||sec()>t)break;
      if(n%(width/3)&&n>=width&&width>=6)window(n-width,n);
    }
    ++round;
  }
  cerr<<" sampled="<<tried<<" fixed="<<solved<<" root="<<noscan<<" cnt="<<totalVisited<<" cycles="<<allcycles<<" conflicts="<<alldom<<" valid="<<totalvalid<<" wins="<<changed;
}
}
int main(int argc,char**argv){
  using namespace eject;
  if(argc!=3)return 2;
  AstraTextReader in;if(!in.load()||!in.finish())return 2;
  order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
  base=eval(order);if(base.bill>capB)return 3;
  long double orig=utility(base);
  if(string(argv[2])=="test"){if(n>8)return 3;prep();band::hardLimit=2000000;band::stopat=30;band::window(0,n);cerr<<" interrupted="<<band::stopped<<" changed="<<band::foundbetter;}
  else if(n>=3&&Q+base.arcs.gain>0)band::solve3(atof(argv[2]));
  for(int i:order)cout<<i+1<<" ";cout<<"\n";
  cerr<<fixed<<setprecision(12)<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}
