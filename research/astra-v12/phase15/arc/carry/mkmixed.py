from pathlib import Path
D=Path(__file__).resolve().parent
s=(D/'carry.cpp').read_text().replace('One pending task per true chain.','Adaptive pending prefix per true chain.').replace('#include <sys/resource.h>','#include <sys/resource.h>\n#include <emmintrin.h>')
a=s.index(' int full=1<<k');b=s.index(' auto&tail=layer',a)
s=s[:a]+''' const int cap=(getenv("PROD")?min(32768,atoi(getenv("PROD"))):16384);
 if(cap<2)throw length_error("bad width");
 struct Grid{
   int maxlag[MaxK]{},stride[MaxK]{},count[MaxK]{},volume=1;
   size_t start=0;
 };
 vector<Grid> g(n+1);
 int loc[Max],aof[Max];int by[MaxK][Max]{};
 alignas(16) unsigned char pre[Max][MaxK]{};
 for(int t=0;t<n;t++){
    int i=seq[t];aof[i]=cover.lane[i];loc[i]=t;
 }
 int cnt[MaxK]{};for(int a=0;a<k;a++)by[a][0]=n;
 for(int i:seq){int a=aof[i];if(++cnt[a]>255)throw length_error("long lane");by[a][cnt[a]]=i;}
 for(int i:seq){
    auto&set=reverse?succs[i]:preds[i];
    for(int j:seq)if(set[j]){
       int b=aof[j],t=reverse?cnt[b]-cover.offset[j]:cover.offset[j]+1;
       pre[i][b]=max(pre[i][b],(unsigned char)t);
    }
 }
 // Estimate later placement opportunities using forward cost of moving i across a contiguous run.
 vector<VL> priority(n,VL(n+1,-INF));
 if(!getenv("AGE"))for(int p=0;p<n;p++){
    int i=seq[p],l=p?seq[p-1]:n,r=p+1<n?seq[p+1]:n;
    L drift=0;
    for(int h=p+1;h<n;h++){
       int j=seq[h];
       if((reverse?succs[j][i]:preds[j][i]))break;
       drift+=o[j]*fee[i]-o[i]*fee[j];
       if(h>hi[i])break;
       int y=h+1<n?seq[h+1]:n;
       priority[i][h]=wt[j][i]+wt[i][y]-wt[j][y]-wt[l][i]-wt[i][r]+wt[l][r]-drift;
    }
    for(int h=n-1;h>p;h--)priority[i][h]=max(priority[i][h],priority[i][h+1]);
 }
 size_t totalTrace=0;
 for(int t=0;t<n;t++){
   int a=aof[seq[t]];
   auto&z=g[t+1];z=g[t];z.start=totalTrace;z.count[a]++;
   z.volume=z.volume/(z.maxlag[a]+1)*(z.maxlag[a]+2);z.maxlag[a]++;
   while(z.volume>cap){
     int drop=-1;L lowrank=LLONG_MAX;
     for(int b=0;b<k;b++)if(z.maxlag[b]){
        int i=by[b][z.count[b]-z.maxlag[b]+1];
        L val=priority[i][t+1];
        if(val==-INF)val+=loc[i];
        if(val<lowrank)lowrank=val,drop=b;
     }
     z.volume=z.volume/(z.maxlag[drop]+1)*z.maxlag[drop];z.maxlag[drop]--;
   }
   int scale=1;for(int b=0;b<k;b++){z.stride[b]=scale;scale*=z.maxlag[b]+1;}
   totalTrace+=z.volume/(1+z.maxlag[a]);
   if(geo){for(int b=0;b<k;b++)geo<<(b==a?0:z.maxlag[b])<<" ";geo<<"\\n";}
 }
 vector<Level> layer[2];for(auto&d:layer)d.resize(cap);
 vector<uint64_t> trace(totalTrace);layer[0][0].active=1;
 if(stat)firstOffset=sec();L total=0;
 for(int t=0;t<n;t++){
   if(!(t&3)&&sec()>deadline)return -1;
   auto&z=g[t+1];auto&old=g[t];int a=aof[seq[t]],item=seq[t];
   auto prev=layer[t&1].data(),next=layer[1-(t&1)].data();total+=o[item];
   alignas(16) unsigned char taken[MaxK]{};
   int top[MaxK],els[MaxK],d=0;Mask valid=0;
   int lag[MaxK],oldid=0,r=t;L tokens=total;
   size_t pos=z.start+z.volume/(z.maxlag[a]+1);
   for(int b=0;b<k;b++){
     lag[b]=z.maxlag[b];
     taken[b]=z.count[b]-lag[b];
     top[b]=by[b][taken[b]];
     oldid+=(lag[b]-(b==a))*old.stride[b];
     r-=lag[b];
     if(lag[b]){
        els[d++]=b;
        for(int j=taken[b]+1;j<=z.count[b];j++)tokens-=o[by[b][j]];
     }
     if(taken[b])valid|=1u<<b;
   }
   for(int id=z.volume-1;id>=0;id--){
      auto&v=next[id];
      if(lag[a])v=prev[oldid];
      else{
       Mask live=0;uint64_t bits=0;
       __m128i cnts=_mm_load_si128((const __m128i*)taken);
       for(Mask mask=valid;mask;mask&=mask-1){
         int b=low(mask),j=top[b];
         if((a!=b&&lag[b]==z.maxlag[b])||r<lo[j]||r>hi[j])continue;
         auto&u=b==a?prev[oldid+old.stride[a]]:next[id+z.stride[b]];
         if(!u.active)continue;
         __m128i wanted=_mm_load_si128((const __m128i*)pre[j]);
         if(_mm_movemask_epi8(_mm_cmpeq_epi8(_mm_max_epu8(cnts,wanted),cnts))!=65535)continue;
         L bestval=LLONG_MIN;int win=0;
         if(!r)bestval=0;
         else for(Mask x=u.active;x;x&=x-1){
            int h=low(x),i=h==b?by[h][taken[h]-1]:top[h];L y=u.d[h]+wt[i][j];
            if(y>bestval)bestval=y,win=h;
         }
         v.d[b]=bestval-(tokens-o[j])*fee[j];live|=1u<<b;bits|=uint64_t(win)<<(4*b);
       }
       v.active=live;trace[--pos]=bits;
       if(live){cells++;labels+=__builtin_popcount(live);}
      }
      if(!id)break;
      for(int w=0;w<d;w++){
         int b=els[w];
         if(lag[b]){
            --lag[b];oldid-=old.stride[b];r++;
            top[b]=by[b][++taken[b]];valid|=1u<<b;tokens+=o[top[b]];break;
         }
         lag[b]=z.maxlag[b];oldid+=old.stride[b]*lag[b];r-=lag[b];
         for(int j=0;j<lag[b];j++)tokens-=o[by[b][taken[b]--]];
         top[b]=by[b][taken[b]];if(!taken[b])valid&=~(1u<<b);
      }
   }
   if(pos!=z.start)throw logic_error("address");
 }
''' + s[b:]
a=s.index('    int t=n-1,r=n;Mask M=0');b=s.index('    L sc=0,u=0;',a)
s=s[:a]+'''    int t=n-1,r=n;int rem[MaxK]{};Seq candidate(n);
    while(t>=0){
      auto&z=g[t+1];int a=aof[seq[t]];
      if(rem[a]){--rem[a];--t;continue;}
      int address=0;
      for(int h=k-1;h>=0;h--)if(h!=a)address=address*(z.maxlag[h]+1)+rem[h];
      int prev=trace[z.start+address]>>(4*b)&15;
      candidate[--r]=by[b][z.count[b]-rem[b]];
      if(a==b)--t;else ++rem[b];
      b=prev;
    }
    if(r)throw logic_error("trace");
''' +s[b:]
(D/'mixed.cpp').write_text(s)
