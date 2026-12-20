#pragma once
namespace portable {
using namespace routing;
constexpr int B=8,K=8,N=1<<B;
constexpr double Bad=-1.e90;
using U=uint64_t;
struct Matrix{
  double val[B][B];unsigned text[B][B];
};
struct Group{
  int n=0,id[B],constraint[B]{},need=0,base=0;
  I64 o=0,p=0;
  unordered_map<U,int> cache;
};
struct Step{double val=Bad;short link=-1;};
struct Solver{
  int owner[Max],where[Max],tag[Max],line[Max],k,m,M,span;
  int end,freeLen[1<<K],fixedLen[Max+1];
  I64 freeTok[1<<K],fixedTok[Max+1];
  double w[Max][Max],H,rate,until=1e100;
  int residual[Max+1];
  vector<Group> cells;
  vector<Matrix> blocks;
  vector<Step> space;
  bool overflow=false;
  long long labels=0,joins=0,mats=0;
  Seq fixed,movable;
  void init(const Seq&p,double mu){
     H=max(1,Q+eval(p).arcs.gain);rate=H*mu*invB;
     for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]=arc[i][j].gain-H*arc[i][j].risk/500000.;
  }
  bool setup(const Seq&p,const Seq&cuts,const Seq&chosen){
     M=int(cuts.size())-1;cells.clear();cells.resize(M);blocks.clear();overflow=false;
     movable=chosen;fixed.clear();k=chosen.size();
     assert(k>=0&&k<=K);
     fill_n(tag,M,-1);
     for(int i=0;i<k;i++)tag[movable[i]]=i;
     for(int a=0;a<M;a++){
        auto&b=cells[a];b.n=cuts[a+1]-cuts[a];assert(b.n>0&&b.n<=B);
        if(tag[a]<0){line[a]=fixed.size();fixed.push_back(a);}
        for(int j=0;j<b.n;j++){
           int x=p[cuts[a]+j];b.id[j]=x;b.o+=job[x].tok;b.p+=job[x].fee;
           owner[x]=a;where[x]=j;
        }
     }
     for(int x=0;x<n;x++)for(int y:pre[x]){
        int a=owner[x],v=owner[y];auto&b=cells[a];
        if(a==v)b.constraint[where[x]]|=1<<where[y];
        else if(tag[v]>=0)b.need|=1<<tag[v];
        else b.base=max(b.base,line[v]+1);
     }
     m=fixed.size();span=B*(k+1);end=1<<k;
     if(1LL*span*(m+1)*end>5500000)return false;
     space.assign((m+1)*end*span,{});
     fixedLen[0]=0;fixedTok[0]=0;
     for(int j=0;j<m;j++){
         auto&b=cells[fixed[j]];
         fixedLen[j+1]=fixedLen[j]+b.n;fixedTok[j+1]=fixedTok[j]+b.o;
     }
     freeLen[0]=0;freeTok[0]=0;
     for(int s=1;s<end;s++){
        int a=__builtin_ctz(s),t=s&(s-1);auto&b=cells[movable[a]];
        freeLen[s]=freeLen[t]+b.n;freeTok[s]=freeTok[t]+b.o;
     }
     return true;
  }
  Matrix* get(int a,int pos){
     auto&b=cells[a];int h=b.n;U pattern=0;
     unsigned allowed[B]{};
     for(int j=0;j<h;j++){
        int x=b.id[j],l=max(0,Lo[x]-pos),r=min(h-1,Hi[x]-pos);
        if(l>r)return nullptr;
        for(int t=l;t<=r;t++)allowed[t]|=1<<j;
     }
     for(int i=0;i<h;i++)pattern|=U(allowed[i])<<(i*8);
     if(auto it=b.cache.find(pattern);it!=b.cache.end())return &blocks[it->second];
     if(blocks.size()>=40000){overflow=true;return nullptr;}
     b.cache[pattern]=blocks.size();blocks.emplace_back();++mats;
     Matrix*mat=&blocks.back();
     int full=(1<<h)-1;I64 amount[N]{};int enter[N]{};
     for(int s=1;s<=full;s++){
        int j=__builtin_ctz(s);amount[s]=amount[s&(s-1)]+job[b.id[j]].tok;
        if(s<full){
           int ok=allowed[__builtin_popcount(s)]&~s;
           for(int z=ok;z;z&=z-1)if((b.constraint[__builtin_ctz(z)]&s)==b.constraint[__builtin_ctz(z)])enter[s]|=z&-z;
        }
     }
     double value[N][B];unsigned word[N][B];
     for(int first=0;first<h;first++){
        fill_n(mat->val[first],h,Bad);
        if(!(allowed[0]>>first&1)||b.constraint[first])continue;
        for(int s=1;s<=full;s++)fill_n(value[s],h,Bad);
        value[1<<first][first]=0;word[1<<first][first]=first;
        for(int s=1<<first;s<full;s++)if(s>>first&1){
           for(int u=enter[s];u;u&=u-1){
              int j=__builtin_ctz(u),x=b.id[j];
              int prev=-1;double best=Bad;
              for(int z=s;z;z&=z-1){
                 int y=__builtin_ctz(z);double v=value[s][y]+w[b.id[y]][x];
                 if(v>best){best=v;prev=y;}
              }
              if(prev>=0){
                 int next=s|(1<<j);value[next][j]=best-rate*(amount[s]*job[x].fee);
                 word[next][j]=(word[s][prev]<<3)|j;
              }
           }
        }
        for(int j=0;j<h;j++)if(value[full][j]>Bad/2){
           mat->val[first][j]=value[full][j];mat->text[first][j]=word[full][j];
        }
     }
     return mat;
  }
  Step* row(int t,int s){return space.data()+((t*end+s)*span);}
  int cell(int t,int axis)const{return axis==k?fixed[t-1]:movable[axis];}
  Seq solve(){
     int firstOffer=-1;
     for(int t=0;t<=m;t++){
        if(sec()>=until)return {};
        for(int s=0;s<end;s++){
           int pos=fixedLen[t]+freeLen[s];if(pos==n)continue;
           Step*old=row(t,s);I64 tok=fixedTok[t]+freeTok[s];
           int last[(K+1)*B],link[(K+1)*B],count=0;
           double gain[(K+1)*B];
           if(!pos){last[count]=n;gain[count]=0;link[count++]=0;}
           else for(int axes=s|((t>0)<<k);axes;axes&=axes-1){
              int i=__builtin_ctz(axes);auto&b=cells[cell(t,i)];
              for(int j=0;j<b.n;j++){
                 int l=i*B+j;if(old[l].val<=Bad/2)continue;
                 last[count]=b.id[j];gain[count]=old[l].val;link[count++]=l;
              }
           }
           if(!count)continue;
           ++labels;
           for(int ax=((end-1)^s)|((t<m)<<k);ax;ax&=ax-1){
             int i=__builtin_ctz(ax),a=i==k?fixed[t]:movable[i];
             auto&b=cells[a];if((b.need&~s)||b.base>t)continue;
             auto*P=get(a,pos);if(overflow)return {};if(!P)continue;
             Step*next=row(t+(i==k),i==k?s:(s|1<<i))+i*B;
             double bill=rate*(tok*b.p);
             for(int f=0;f<b.n;f++){
                double best=Bad;int source=0,x=b.id[f];
                for(int j=0;j<count;j++){
                   double v=gain[j]+w[last[j]][x];if(v>best)best=v,source=link[j];
                }
                for(int j=0;j<b.n;j++){
                   double v=best+P->val[f][j]-bill;
                   if(v>next[j].val){next[j].val=v;next[j].link=source*B+f;}
                }
                joins+=count+b.n;
             }
           }
        }
     }
     auto*tail=row(m,end-1);int arg=-1;
     for(int j=0;j<span;j++)if(tail[j].val>Bad/2&&(arg<0||tail[j].val>tail[arg].val))arg=j;
     if(arg<0)return {};
     Seq q(n);int t=m,s=end-1;
     for(int step=M;step;step--){
        int ax=arg/B,last=arg%B,a=cell(t,ax),code=row(t,s)[arg].link;
        if(ax==k)--t;else s^=1<<ax;
        int pos=fixedLen[t]+freeLen[s];auto&b=cells[a];
        auto*P=get(a,pos);assert(P);
        unsigned path=P->text[code%B][last];
        for(int j=b.n-1;j>=0;j--){q[pos+j]=b.id[path&7];path>>=3;}
        arg=code/B;
     }
     assert(eval(q).bill!=INF);return q;
  }
};
}
