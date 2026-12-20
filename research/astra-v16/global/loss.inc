  using U=uint64_t;
  struct Entry {U left;int task,era;double gap;};
  static constexpr int HSIZE=1<<16;
  Entry table[HSIZE]{};
  struct Record {I64 excess=0;int gain=0,risk=0;};
  Record saved[HSIZE]{};
  I64 integer_extra[L+2][L+2];
  long long certified=0,retained=0;
  bool dominates(const Record&a,const Record&b,int edges)const{
    if(a.excess>b.excess)return false;
    using Wide=__int128;
    Wide diff=Wide(500000)*(a.excess-b.excess)+Wide(capB)*(a.risk-b.risk);
    int scale=Q+a.gain+(diff>0?100000*(n-1-edges):0);
    return Wide(500000)*capB*(a.gain-b.gain)>=diff*scale;
  }
  int nodes[L+2],order[L+2][L+2],slots[L+2];
  U need[L+2];double extra[L+2][L+2],remaining;
  int source,target,m,era=0,spent=0;
  long long ended=0; double topResidual=-1e99;
  Seq full;
  void dfs(U mask,int last,int t,double gap,Record rec){
    if(++spent>60000)return;
    if(!mask){
       double final=gap-red[last][m];topResidual=max(topResidual,final);
       if(final>=-1.e-4){
         ended++;
         double pt=points(full);
         if(pt>best+1.e-12)best=pt,ans=full,success++;
       }
       return;
    }
    unsigned hash=unsigned(((mask*0x9e3779b97f4a7c15ULL)^(last*0x517cc1b727220a95ULL))>>48);
    auto &cache=table[hash];
    if(cache.era==era&&cache.left==mask&&cache.task==last&&cache.gap>=gap){
#ifdef SAFE
       if(dominates(saved[hash],rec,max(0,t-source-(source==0)))){certified++;return;}
       retained++;
#else
       return;
#endif
    }
#ifdef SAFE
    saved[hash]=rec;
#endif
    cache={mask,last,era,gap};
    for(int j=0;j<slots[last];j++){
       int i=order[last][j];double h=gap-red[last][i];
       if(h<-.0001||spent>=60000)break;
       if(!(mask>>i&1)||(need[i]&mask))continue;
       int x=nodes[i+1];if(Lo[x]>t||Hi[x]<t)continue;
       U after=mask^(U(1)<<i);
       for(U z=after;z;z&=z-1)h-=extra[i][__builtin_ctzll(z)];
       if(h<-.0001)continue;
       Record child=rec;
#ifdef SAFE
       auto e=arc[nodes[last]][x];
       child.gain+=e.gain;child.risk+=e.risk;
       for(U z=after;z;z&=z-1)child.excess+=integer_extra[i][__builtin_ctzll(z)];
#endif
       full[t]=x;dfs(after,i+1,t+1,h,child);
    }
  }
  void run(Job z){
    auto &A=pop[z.a],&B=pop[z.b];
    source=z.i;target=z.j;m=target-source;era++;
    nodes[0]=source?A.p[source-1]:n;nodes[m+1]=target<n?B.p[target]:n;
    int r=0;
    for(int t=0;t<target;t++)if(A.pos[B.p[t]]>=source)nodes[++r]=B.p[t];
    assert(r==m);tried++;
    matching(nodes,m);
    topResidual=-1e99;remaining=z.rank*pow(1.+m,1.32);
    for(int i=0;i<=m;i++){
       slots[i]=0;
       for(int j=0;j<m;j++)if(red[i][j]<=remaining+.0001)order[i][slots[i]++]=j;
       sort(order[i],order[i]+slots[i],[&](int a,int b){return red[i][a]<red[i][b];});
    }
    for(int i=0;i<m;i++){
       need[i]=0;
       int x=nodes[i+1];
       for(int j=0;j<m;j++){
          int y=nodes[j+1];
          if(preds[x][y])need[i]|=U(1)<<j;
          integer_extra[i][j]=preds[y][x]?0:max<I64>(0,job[x].tok*job[y].fee-job[y].tok*job[x].fee);
          extra[i][j]=rate*integer_extra[i][j];
       }
    }
    full=A.p;copy(B.p.begin()+target,B.p.end(),full.begin()+target);
    spent=0;dfs((U(1)<<m)-1,0,source,remaining,{});
    work+=spent;miss+=spent>=60000;
  }
