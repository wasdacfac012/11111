// Insert within namespace bridge after prepare, before chain.
// Mode 0: new convex position table, 1: exact discrete chain convolution.
namespace conditional {
using Progress=array<unsigned short,K>;
using Deltas=array<double,K>;
constexpr int R=Max+K;
static double surcharge[Max][R],group[R][R],flatClaim[Max],neutralV[N][N];
static I64 discrete[Max][Max];
static int offset[K],low[Max],high[Max];
struct Seg { I64 a; int m; };
static bool lessSeg(const Seg& x,const Seg& y){return x.a*y.m<y.a*x.m;}
bool build(bool exact=false){
    int w=0;
    for(int c=0;c<k;c++){offset[c]=w;w+=len[c]+1;}
    for(int u=0;u<n;u++){
       I64 start=0,fixed=0;
       int left=0,total=0;
       vector<Seg> all;
       I64 d[Max]={},z[Max];
       for(int c=0;c<k;c++){
          int lo=0,hi=len[c],o=offset[c];
          I64 x[Max],v=0;
          for(int j=0;j<len[c];j++){
             int a=ch[c][j];
             v+=max<I64>(0,-flip(job[u],job[a]));
             if(a==u)lo=max(lo,j),hi=min(hi,j);
             if(preds[u][a]||Hi[a]<Lo[u])lo=max(lo,j+1);
             if(succs[u][a]||Lo[a]>Hi[u])hi=min(hi,j);
          }
          if(lo>hi)return false;
          x[0]=v;
          for(int j=0;j<len[c];j++)x[j+1]=x[j]+flip(job[u],job[ch[c][j]]);
          start+=x[lo];left+=lo;
          I64 mi=*min_element(x+lo,x+hi+1),h=x[hi];
          fixed+=mi;
          for(int j=len[c];j>=0;j--){
             if(j>=lo&&j<hi)h=min(h,x[j]);
             surcharge[u][o+j]=double(h-mi)*(.5*den);
          }
          if(exact){
              int size=hi-lo;
              fill_n(z,total+size+1,INF);
              for(int j=0;j<=total;j++)for(int f=0;f<=size;f++)
                  z[j+f]=min(z[j+f],d[j]+x[lo+f]);
              total+=size;copy_n(z,total+1,d);
          }else{
              int b=all.size();
              for(int j=lo;j<hi;j++){
                 Seg slope{x[j+1]-x[j],1};
                 while(int(all.size())>b&&lessSeg(slope,all.back())){
                    slope.a+=all.back().a;slope.m+=all.back().m;all.pop_back();
                 }
                 all.push_back(slope);
              }
              total+=hi-lo;
          }
       }
       flatClaim[u]=fixed*(.5*den);low[u]=left;high[u]=left+total;
       if(left>Hi[u]||left+total<Lo[u])return false;
       if(exact){
           for(int j=0;j<=total;j++)discrete[left+j][u]=d[j];
       }else{
           sort(all.begin(),all.end(),lessSeg);
           int pos=left;discrete[pos][u]=start;
           for(auto item:all){
               // Floor each interior height exactly, including negative slopes.
               for(int j=1;j<=item.m;j++)discrete[++pos][u]=(start*item.m+item.a*j)/item.m;
               start+=item.a;
           }
           assert(pos==left+total);
       }
       // Keep the previous lower bound outside the new feasible rank interval.
       for(int t=left;t<=left+total;t++)unary[t][u]=discrete[t][u]*(.5*den);
    }
    for(int c=0;c<k;c++){
       int o=offset[c];
       fill_n(group[o+len[c]],w,0.);
       for(int j=len[c]-1;j>=0;j--)for(int y=0;y<w;y++)
          group[o+j][y]=group[o+j+1][y]+surcharge[ch[c][j]][y];
    }
    return true;
}
void reprice(){
    for(int t=0;t<=n;t++)neutralV[t][n]=0;
    fill_n(neutralV[n],n,neg);
    for(int t=n-1;t>=0;t--)for(int u=0;u<n;u++){
       double z=t>=Lo[u]&&t<=Hi[u]?neutralV[t+1][nxt[u]]-price[t][u]-flatClaim[u]:neg;
       neutralV[t][u]=plusT(z,neutralV[t+1][u]);
    }
}
// On entry, p is the OLD progress vector and z is a COPY of the parent's deltas.
// On exit, z belongs to the child after taking head u of chain h.
inline double advance(int t,const Progress&p,int h,int u,Deltas&z){
    int y=offset[h]+p[h];double take=0;
    for(int c=0;c<k;c++){
       int x=offset[c]+p[c];
       take+=surcharge[u][x];
       if(c!=h)z[c]+=group[x][y+1]-group[x][y];
    }
    z[h]-=take;
    double v=0;
    for(int c=0;c<k;c++){
       int a=ch[c][p[c]+(c==h)];
       if(a!=n)v+=min(chainV[t+1][a],neutralV[t+1][a]-z[c]);
    }
    return v;
}
}
