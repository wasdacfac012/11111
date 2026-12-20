 I64 forward[N][2],fixes=0;
 I64 allowed(int x,int y)const{
    int i=head[x],j=(y==n?n+1:y);
    if(i==j)return NEG;
    const Piece&u=part[i];const Piece&v=part[j];
    int lo=max(u.l,v.l-u.t),hi=min(u.h,v.h-u.t);
    if(lo>hi)return NEG;
    if((u.pre&v.set).any())return NEG;
    auto cover=~(u.set|v.set);
    auto r=(u.pre|v.pre)&cover,s=(u.suc|v.suc)&cover;
    if((r&s).any())return NEG;
    lo=max(lo,int(r.count()));hi=min(hi,n-u.t-v.t-int(s.count()));
    if(lo>hi)return NEG;
    I64 cs=flat?0:ab(u,v)-floor2(u,v);
    if(cs+bill>capB)return NEG;
    I64 reward=arc[x][y].gain*500000LL-H*arc[x][y].risk;
    if(cs&&capB>0)reward-=I64(Z(H)*500000*cs/capB);
    return reward;
 }
 bool lock(int u,int x,I64 &sum){
    chosen[u]=x;
    for(int w:{l[u]/2,r[u]/2}){
       if((va[w]>=0&&chosen[va[w]]<0)||(vb[w]>=0&&chosen[vb[w]]<0))continue;
       auto [i,j]=wireedge(w);
       if(!add(i,j))return false;
       sum+=arc[i][j].gain*500000LL-H*arc[i][j].risk;
    }
    return true;
 }
 inline bool scoreOK(I64 s,I64 total)const{
    if(s<=NEG/2)return false;
    if(Q+ref.gain==0)return true;
    return Z(total+s-rootW)*capB>Z(H)*500000*(bill-ref.bill);
 }
 int forced[N];
 void dfs2(int d,I64 total){
    if(node>=stop)return;
    ++node;
    if(d==k){
      if(!scoreOK(0,total)){++bounds;return;}
      ++leaves;
      Seq v=realize(chosen);assert(!v.empty());
      auto c=read_cost(v);assert(c.bill==bill);
      if(c.value()>best.value()){answer=v;best=c;++wins;}
      return;
    }
    after[k][0]=after[k][1]=0;
    for(int t=k-1;t>=0;--t){
       int curr=order[t],prev=t?order[t-1]:-1;
       after[t][0]=after[t][1]=NEG;
       for(int x=0;x<2;++x)for(int y=0;y<2;++y){
          I64 q=0;
          if((chosen[curr]>=0&&chosen[curr]!=y)||(prev>=0&&chosen[prev]>=0&&chosen[prev]!=x))q=NEG;
          else for(int w:use[t]){
             int ia=va[w],ib=vb[w];
             if((ia<0||chosen[ia]>=0)&&(ib<0||chosen[ib]>=0))continue;
             int a0=ia<0?0:ia==curr?y:x;
             int b0=ib<0?0:ib==curr?y:x;
             I64 a1=allowed(source(a0?a[w]:w),target(b0?b[w]:w));
             if(a1<=NEG/2){q=NEG;break;}
             q+=a1;
          }
          score[t][x][y]=q;
          if(q>NEG/2&&after[t+1][y]>NEG/2)after[t][x]=max(after[t][x],q+after[t+1][y]);
       }
       if(max(after[t][0],after[t][1])<=NEG/2){++prunes;return;}
    }
    if(!scoreOK(after[0][0],total)){++bounds;return;}
    I64 bestGap=-1;
    int j=-1,v=-1;int len=d;
    forward[0][0]=forward[0][1]=0;
    for(int t=0;t<k;t++){
       I64 g[2];
       for(int y=0;y<2;++y){
          forward[t+1][y]=max(forward[t][0]+score[t][0][y],forward[t][1]+score[t][1][y]);
          g[y]=forward[t+1][y]+after[t+1][y];
       }
       int u=order[t];
       if(chosen[u]>=0)continue;
       int x=g[1]>g[0];
       if(!scoreOK(g[1-x],total)){
          forced[len++]=2*u+x;
       }else if(abs(g[1]-g[0])>bestGap){
          bestGap=abs(g[1]-g[0]);j=u;v=x;
       }
    }
    int st=top;
    if(len>d){
       fixes+=len-d;int h=d;
       for(;h<len;){
          int a=forced[h++];
          if(!lock(a/2,a%2,total)){++prunes;break;}
          if(h==len)dfs2(len,total);
       }
       for(int y=d;y<h;++y)chosen[forced[y]/2]=-1;
       rollback(st);return;
    }
    assert(j>=0);
    for(int a:{v,1-v}){
       I64 g=total;
       if(lock(j,a,g))dfs2(d+1,g);else ++prunes;
       chosen[j]=-1;rollback(st);
       if(node>=stop)return;
    }
 }
