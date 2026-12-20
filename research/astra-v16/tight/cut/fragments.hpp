// Roll out the remaining intact fragments, screening prefix states by a small
// Hamilton path DP. All candidate routes pass through consider/eval.
namespace fragment{
constexpr int R=6;
struct Segment{int x,y;};
struct Summary{int lo,hi;Load load;};
Summary interval[Max][Max];
int prefix[Max][Max],index[Max],id[Max];
Segment orig[R+2];int count;
int links(int a,int b,int x,int y){
 return prefix[b+1][y+1]-prefix[a][y+1]-prefix[b+1][x]+prefix[a][x];
}
void setup(const Seq&seq){
 for(int i=0;i<n;i++){
    id[i]=seq[i];index[id[i]]=i;
    Summary s{0,n-1,{}};
    for(int j=i;j<n;j++){
       int h=seq[j];
       s.lo=max(s.lo,low[h]-j+i);s.hi=min(s.hi,high[h]-j+i);
       s.load=s.load+loads[h];interval[i][j]=s;
    }
 }
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)
    prefix[i+1][j+1]=prefix[i][j+1]+prefix[i+1][j]-prefix[i][j]+int(pred[id[j]][id[i]]);
}
void collect(const State&s){
 count=0;
 for(int i=0;i<n;){
   if(s.used[id[i]]){++i;continue;}
   int start=i;while(++i<n&&!s.used[id[i]]){}
   orig[count++]={start,i-1};
   if(count>R+1)break;
 }
}
double solve(Move&m,int t,int traceIndex,const vector<Prev>&traces,bool rev,double price,L anchorBill,bool useKey){
 if(count>R+1)return 1.e40;
 Segment seg[R+2];
 int k=0,z=index[m.y];
 for(int i=0;i<count;i++){
    auto [x,y]=orig[i];
    if(z<x||z>y)seg[k++]={x,y};
    else{
       if(x<z)seg[k++]={x,z-1};
       if(z<y)seg[k++]={z+1,y};
    }
 }
 if(!k||k>R)return k?1.e40:m.val;
 int need[R]{},start[R],finish[R],len[R],at[1<<R];
 Summary data[R];
 for(int i=0;i<k;i++){
    auto [a,b]=seg[i];
    data[i]=interval[a][b];
    start[i]=road.root[id[a]];finish[i]=id[b];len[i]=b-a+1;
    for(int j=0;j<i;j++)if(links(seg[j].x,seg[j].y,a,b))need[i]|=1<<j;
 }
 double dp[1<<R][R],cost[R][1<<R];
 int back[1<<R][R];
 int all=(1<<k)-1;
 for(int i=0;i<k;i++){
    cost[i][0]=0;
    for(int h=1;h<(1<<i);h++)
      cost[i][h]=cost[i][h&(h-1)]+price*flip(data[__builtin_ctz(h)].load,data[i].load);
 }
 at[0]=t+1;
 for(int h=1;h<=all;++h){
    at[h]=at[h&(h-1)]+len[__builtin_ctz(h)];
    for(int p=h;p;p&=p-1){
      int i=__builtin_ctz(p),q=h^(1<<i),s=at[q];
      double best=1.e40;int arg=-1;
      if(s>=data[i].lo&&s<=data[i].hi&&!(need[i]&~q)){
         if(!q)best=mat[m.y][start[i]];
         else for(int w=q;w;w&=w-1){
            int j=__builtin_ctz(w);double v=dp[q][j]+mat[finish[j]][start[i]];
            if(v<best)best=v,arg=j;
         }
         best+=cost[i][((1<<i)-1)&~q];
      }
      dp[h][i]=best;back[h][i]=arg;
    }
 }
 int end=-1;double value=1.e39;
 for(int j=0;j<k;j++){
    double f=dp[all][j]+mat[finish[j]][road.root[n]];
    if(f<value)value=f,end=j;
 }
 if(end<0)return 1.e40;
 value+=m.chosen+price*(m.bill-anchorBill);
 if(value<-.2){
    Seq witness(n);
    witness[t]=m.y;
    for(int i=t-1;i>=0;--i)witness[i]=traces[traceIndex].x,traceIndex=traces[traceIndex].h;
    int pos=n;
    for(int h=all;h;){
       for(int j=seg[end].y;j>=seg[end].x;j--)witness[--pos]=id[j];
       int q=end;end=back[h][q];h^=1<<q;
    }
    assert(pos==t+1);
    if(rev)reverse(witness.begin(),witness.end());
    consider(witness);
 }
 return useKey?value:m.val;
}
}
