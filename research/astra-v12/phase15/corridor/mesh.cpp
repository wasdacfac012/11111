// Independent research. Each layer projects each feasible incumbent on chain
// counters. Distinct counters may choose different parents. No inherited pair order.
#define CROSS_WARM_ONLY
#define main unused_cross
#include "cross.cpp"
#undef main
namespace crossing {
using U128=__uint128_t;
constexpr U128 sep=U128(0x8080808080808080ULL)<<64|U128(0x8080808080808080ULL);
constexpr int maxTrace=26400000,maxA=74000;
struct Layer{
 U128 q;I64 tokens;unsigned mask;
 W score[K];unsigned node[K];short last[K];
};
U128 requirements[Max];int indexer[K][130];
Seq p2;long long theoretical=0;int peak=0;int altered=0;int cross1=0,cross2=0,foreign=0;
int makeIndex(int* left,int*right,int cap,int variant){
 int lo[K],hi[K];bool keep[K][130]={};int r[K];int total=1;
 for(int a=0;a<k;a++){
   lo[a]=min(left[a],right[a]);hi[a]=max(left[a],right[a]);
   r[a]=1+(hi[a]>lo[a]);total*=r[a];keep[a][lo[a]]=keep[a][hi[a]]=true;
 }
 if(total>cap)return -1;
 for(int d=1;d<128;d++){
   bool progress=false;
   for(int a=0;a<k;a++){
    if(r[a]==hi[a]-lo[a]+1)continue;
    if(total+total/r[a]>cap)continue;
    int q=(variant==0?lo[a]+((d+1)/2):variant==1?left[a]+(left[a]<right[a]?1:-1)*d:lo[a]+(hi[a]-lo[a])/2+((d%2==0)?d/2:-d/2));
    if(variant==0&&d%2==0)q=hi[a]-d/2;
    if(q<lo[a]||q>hi[a]||keep[a][q])continue;
    keep[a][q]=true;total+=total/r[a];r[a]++;progress=true;
   }
   if(!progress)break;
 }
 int base=1;
 for(int a=0;a<k;a++){
   int id=0;for(int b=0;b<=length[a]+1;b++)indexer[a][b]=keep[a][b]?base*id++:-1;
   base*=id;
 }
 if(total!=base)throw logic_error("mixed-radix");
 theoretical+=total;return total;
}
bool mesh(Seq &a,Seq &b,int cap,int variant,double limit){
 int h=max(1,Q+val.arcs.gain);
 if(k>K)return false;
 for(int j=0;j<k;j++)if(length[j]>127)return false;
 if(cap<1||cap>6000000)return false;
 for(int j=0;j<n;j++){
   for(int i=0;i<=n;i++)W0[j][i]=500000LL*arc[i][j].gain-I64(h)*arc[i][j].risk;
   for(int v:pre[j])pred[j][chain[v]]=max(pred[j][chain[v]],1+order[v]);
   for(int i=0;i<k;i++)requirements[j]|=U128(pred[j][i])<<(8*i);
 }
 auto F=unique_ptr<Layer[]>(new Layer[maxA]);
 auto G=unique_ptr<Layer[]>(new Layer[maxA]);
 unique_ptr<unsigned[]> T(new unsigned[maxTrace]);unsigned ct=1;
 unique_ptr<int[]> index(new int[cap]);
 int lo[K]={},hi[K]={};
 F[0].q=0;F[0].mask=1;F[0].tokens=0;F[0].score[0]=0;F[0].node[0]=0;F[0].last[0]=n;
 int rows=1;
 for(int t=0;t<n;t++){
   if(sec()>=limit)return false;
   ++lo[chain[a[t]]];++hi[chain[b[t]]];int dim=makeIndex(lo,hi,cap,variant);
   if(dim<0)return false;
   fill(index.get(),index.get()+dim,-1);
   int used=0;cells+=rows;
   for(int r=0;r<rows;r++){
     auto &v=F[r];U128 word=v.q;
     int cur[K],delta[K],base=0;unsigned M=(1U<<k)-1;
     for(int j=0;j<k;j++){
       cur[j]=unsigned(word>>(8*j))&127;int old=indexer[j][cur[j]];int next=indexer[j][cur[j]+1];
       if(old<0)M&=1U<<j;
       if(next<0)M&=~(1U<<j);
       base+=old;delta[j]=next-old;
     }
     while(M){
       int j=__builtin_ctz(M);M&=M-1;
       int x=C[j][cur[j]];
       if(Lo[x]>t||Hi[x]<t||(((word|sep)-requirements[x])&sep)!=sep)continue;
       W best=neg;unsigned parent=0;auto w=W0[x];
       unsigned choices=v.mask;arcs+=__builtin_popcount(choices);
       while(choices){
        int i=__builtin_ctz(choices);choices&=choices-1;
        W value=v.score[i]+W(w[v.last[i]])*capB;
        if(value>best){best=value;parent=v.node[i];}
       }
       int&dst=index[base+delta[j]];
       if(dst==-1){
        if(used>=maxA)return false;
        dst=used++;auto&u=G[dst];u.mask=0;u.tokens=v.tokens+job[x].tok;u.q=v.q+(U128(1)<<(8*j));
       }
       auto &u=G[dst];u.score[j]=best-W(h)*500000*(v.tokens*job[x].fee);u.last[j]=x;u.mask|=1U<<j;
       if(ct>=maxTrace)return false;
       u.node[j]=ct;T[ct++]=(parent<<4)|j;states++;
     }
   }
   rows=used;peak=max(rows,peak);swap(F,G);
 }
 if(rows!=1)throw logic_error("incumbent missing");
 auto &last=F[0];W top=neg;
 for(int j=0;j<k;j++)if(last.mask>>j&1){
   Seq q(n);int cur[K];copy(length,length+k,cur);unsigned trace=last.node[j];
   for(int i=n-1;i>=0;i--){
    auto word=T[trace];int c=word&15;trace=word>>4;q[i]=C[c][--cur[c]];
   }
   Sol v=eval(q);
   if(v.bill==INF||scalar(v,h,1)!=last.score[j])throw logic_error("legality");
   top=max(top,last.score[j]);
   if(raw(v)>raw(val)+1e-12){val=v;p=move(q);++wins;}
 }
 firstGain=top-max(scalar(eval(a),h,1),scalar(eval(b),h,1));if(firstGain<0)throw logic_error("incumbent bound");passes++;
 int pos[Max],posa[Max],posb[Max];for(int i=0;i<n;i++){pos[p[i]]=i;posa[a[i]]=i;posb[b[i]]=i;}
 Mask fa,fb,fp;
 for(int t=0;t<n;t++){
  fa.set(a[t]);fb.set(b[t]);fp.set(p[t]);
  cross1=max(cross1,int((fp&~fa).count()));cross2=max(cross2,int((fp&~fb).count()));
  altered+=p[t]!=a[t]&&p[t]!=b[t];if(t)foreign+=posa[p[t]]!=posa[p[t-1]]+1&&posb[p[t]]!=posb[p[t-1]]+1;
 }
 return true;
}
int meshMain(int argc,char**argv){
 if(argc<4)return 2;
 AstraTextReader in;if(!in.load()||!in.finish())return 2;if(n==1&&Q==0)Q=1;
 makecover();
 Seq a,b;ifstream l(argv[2]),r(argv[3]);int t;while(l>>t)a.push_back(t-1);while(r>>t)b.push_back(t-1);
 if(eval(a).bill>capB||eval(b).bill>capB)return 3;
 p=raw(eval(a))>=raw(eval(b))?a:b;val=eval(p);
 double before=raw(val);
 bool ok=mesh(a,b,argc>4?atoi(argv[4]):65536,argc>5?atoi(argv[5]):0,atof(argv[1]));
 cerr<<setprecision(14)<<"{\"before\":"<<before<<",\"after\":"<<raw(val)<<",\"complete\":"<<int(ok)<<",\"wall\":"<<sec()<<",\"wins\":"<<wins<<",\"k\":"<<k<<",\"area\":"<<theoretical<<",\"peak\":"<<peak<<",\"cells\":"<<cells<<",\"states\":"<<states<<",\"arcs\":"<<arcs<<",\"changed\":"<<altered<<",\"novel_arcs\":"<<foreign<<",\"cross1\":"<<cross1<<",\"cross2\":"<<cross2<<",\"first_gain\":\""<<asstr(firstGain)<<"\"}\n";
 for(int i=0;i<n;i++)cout<<p[i]+1<<(i+1==n?'\n':' ');return 0;
}
}
int main(int argc,char**argv){return crossing::meshMain(argc,argv);}
