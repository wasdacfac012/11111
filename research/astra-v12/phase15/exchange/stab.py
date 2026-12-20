from pathlib import Path
p=Path('phase15/exchange')
a=(p/'rotation.cpp').read_text()
a=a.replace('namespace rot{','namespace rot{')
k=a.index('void initialize()')
a=a[:k]+r'''
// A cut i sends its incoming original segment to j. Unless the old segment
// ends nearby, the two shifted rank windows cannot agree.
short ll[N][N],hh[N][N];
int rcut[N],lcut[N],out[N],inc[N],prevs[N],nexts[N];
long long rej=0;
bool trivial=false;
void demand(){
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      int l=i,r=j;
      int y=v[j],x=u[i];
      int minleft=j==n?n:Lo[y],maxleft=j==n?n:Hi[y];
      int minright=i==0?0:Lo[x]+1,maxright=i==0?0:Hi[x]+1;
      if(i){
        while(l>0&&l-1!=j&&minleft<=hi[l-1][i]+i&&maxleft>=lo[l-1][i]+i){
           if(j<n&&edges&&relation(j,j+1,l-1,l))break;
           l--;
        }
        if(l==0&&minleft<=i&&i<=maxleft)l=-1;
      }else l=-1;
      if(j<n){
        while(r<n&&r!=i-1&&minright<=hi[j][r+1]+j&&maxright>=lo[j][r+1]+j){
           if(i&&edges&&relation(r,r+1,i-1,i))break;
           r++;
        }
        if(r==n&&minright<=j&&j<=maxright)r=n+1;
      }else r=n+1;
      ll[i][j]=l;hh[i][j]=r;
   }
}
inline int gap(int x,int y){
 int a=y<=n?lcut[y]:-1,b=x>=0?rcut[x]:n+1;
 if(a>x||b<y)return 1+(a>x&&b<y&&a>b);
 if(y>n||x<0||inc[x]<0||out[y]<0)return 0;
 int u0=inc[x],v0=out[y];
 // Actual shift of the entire [x,y) must also allow the two exterior adjacent tasks.
 int rr=max(lo[x][y],max(u0?Lo[u[u0]]+1-x:-x,v0<n?Lo[v[v0]]-y:n-y));
 int ss=min(hi[x][y],min(u0?Hi[u[u0]]+1-x:-x,v0<n?Hi[v[v0]]-y:n-y));
 return rr>ss;
}
int needed=0;
int lefts[L],rights[L];
inline bool update(int t,int x,int y){
 int p=prevs[x],q=nexts[x],l,r;
 if(x<y){l=x;r=q;while(r<y){l=r;r=nexts[r];}}
 else{r=x;l=p;while(l>y){r=l;l=prevs[l];}}
 bool same=r==x;
 int d=needed-gap(p,x)-(same?0:gap(l,r));
 out[x]=y;lcut[x]=ll[x][y];
 inc[y]=x;rcut[y]=hh[x][y];lcut[y]=-1;out[y]=-1;
 prevs[y]=l;nexts[y]=r;
 if(l>=0)nexts[l]=y;
 if(r<=n)prevs[r]=y;
 d+=gap(l,y)+gap(y,r)+(same?0:gap(p,x));
 lefts[t]=needed;needed=d;return d<=targetLen-t-1;
}
inline void rollback(int t,int x,int y){
 int l=prevs[y],r=nexts[y];
 if(l>=0)nexts[l]=r;
 if(r<=n)prevs[r]=l;
 out[x]=-1;lcut[x]=-1;needed=lefts[t];
}
''' + a[k:]
a=a.replace('prep();','prep();demand();')
a=a.replace('if(f>floorQ)emit(t,f);',r'''if(f>floorQ){
     if(!record){
       if(prevs[x]<ll[x][endpoint]||nexts[endpoint]>hh[x][endpoint])return;
     }
     emit(t,f);
   }''')
a=a.replace('rr[t]=y;vis[y]=1;recur(t+1,w);vis[y]=0;if(stop)return;',r'''
   if(!record&&!update(t,x,y)){rollback(t,x,y);++rej;continue;}
   rr[t]=y;vis[y]=1;recur(t+1,w);vis[y]=0;
   if(!record)rollback(t,x,y);if(stop)return;''')
a=a.replace('endpoint=rr[0]=i;vis[i]=1;',r'''endpoint=rr[0]=i;vis[i]=1;
    inc[i]=out[i]=-1;prevs[i]=-1;nexts[i]=n+1;lcut[i]=-1;rcut[i]=n+1;needed=0;''')
a=a.replace('search(l,th,l<=4);','bool tst=l%2==0;search(l,th,tst);')
a=a.replace('count+=t>th;',r'''if(t>th){
         if(tst)++count;
         else{
           Seq b;int map[N];iota(map,map+n+1,0);
           for(int i=0;i<l;i++)map[y[i]]=y[(i+1)%l];
           int k=0;
           while(k<=n&&map[k]<n&&int(b.size())<n){b.push_back(order[map[k]]);k=map[k]+1;}
           if(map[k]==n&&eval(b).bill<=capB)++count;
         }
       }''')
a=a.replace('if(posit-prior!=count)abort();','if(tst?posit-prior!=count:tot!=count){cerr<<" k="<<l<<" count="<<count<<" actual="<<tot;abort();}tot=0;')
a=a.replace('l<=9;l++','l<=11;l++')
a=a.replace('<<" moved="<<moved','<<" rejects="<<rej<<" moved="<<moved')
a=a.replace('if(check(path,mapped,l,d))++tot;','if(check(path,mapped,l,d,testonly))++tot;')
(p/'stab.cpp').write_text(a)
a=a.replace('int main(int argc,char**argv){','#ifndef CERTIFY_K\nint main(int argc,char**argv){')+'\n#endif\n'
a=a.replace('if(check(path,mapped,l,d,testonly))++tot;','#ifdef CERTIFY_K\n if(check(path,mapped,l,d,true))++tot;\n#else\n if(check(path,mapped,l,d,testonly))++tot;\n#endif')
(p/'stab.cpp').write_text(a)
