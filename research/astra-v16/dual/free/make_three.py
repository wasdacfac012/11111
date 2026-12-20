from pathlib import Path
s=Path('large.cpp').read_text()
s=s.replace('n>3800000','n>1280000')
a=s.index(' struct State');b=s.index(' vector<State>',a)
s=s[:a]+'''
 struct Pair{
    L best=-inf,next=-inf;
    int pick=-1;
 };
 struct State{
    Pair row[5];int key[4],count=0;
    const Pair& get(int k)const{
       for(int e=0;e<count;++e)if(key[e]==k)return row[e+1];
       return row[0];
    }
    L value(int a,int b)const{
       auto&r=get(a);return r.pick==b?r.next:r.best;
    }
 };
'''+s[b:]
s=s.replace('p[j].v[p[j].j==last]','p[j].get(last).best')
s=s.replace('      L b=p[j].get(last).best;','      auto &sel=p[j].get(last);L b=sel.best;')
s=s.replace('      tried.set(j);','      tried.set(j);\n      if(sel.pick==prev)b=sel.next;')
a=s.index(' L verify(');b=s.index('\n};\n}',a)
s=s[:a]+'''
 L verify(const VL&price){
   table.resize(n*(K+1));
   L value[Max],alt[Max];int after[Max];int ids[Max];
   for(int t=K;t>=0;--t)for(int i=0;i<n;++i){
      auto&r=table[id(t,i)];
      if(pen[id(t,i)]==inf)continue;
      int l=t+jump[i],u=l+num[i];
      int count=0;
      if(u>=K&&l<=K){
        ids[count++]=n;value[n]=alt[n]=0;after[n]=-1;
      }
      if(l<K)for(int j=0;j<n;++j)if(i!=j){
         auto&x=table[id(l,j)].get(i);
         auto&y=table[id(u<K?u:l,j)].get(i);
         auto&a=(x.best>=y.best?x:y);
         if(a.best==-inf)continue;
         L z=max(x.pick==a.pick?x.next:x.best,y.pick==a.pick?y.next:y.best);
         ids[count++]=j;value[j]=a.best+earn[i][j];
         after[j]=a.pick;
         alt[j]=(z==-inf?-inf:z+earn[i][j]);
      }
      auto offer=[&](int k,Pair&v){
         int second=-1;
         for(int h=0;h<count;++h){
           int j=ids[h];if(j==k)continue;
           L b=(k==after[j]?alt[j]:value[j]);
           if(b>v.best){second=v.pick;v.next=v.best;v.best=b;v.pick=j;}
           else if(b>v.next){second=j;v.next=b;}
         }
         if(v.best!=-inf)v.best-=pen[id(t,i)]+price[i];
         if(v.next!=-inf)v.next-=pen[id(t,i)]+price[i];
         return second;
      };
      int b=offer(n+1,r.row[0]);
      // Only the top two choices and their respective successors can
      // change the top two under an exclusion one step farther back.
      auto add=[&](int k){
         if(k<0||k>=n)return;
         for(int d=0;d<r.count;++d)if(r.key[d]==k)return;
         r.key[r.count]=k;
         offer(k,r.row[++r.count]);
      };
      for(int j:{r.row[0].pick,b})if(j>=0){add(j);add(after[j]);}
   }
   L top=-inf;
   for(int i=0;i<n;++i)top=max(top,table[i].row[0].best);
   return top+accumulate(price.begin(),price.end(),0LL)-downward(Z(T)*c.C,capB);
 }
'''+s[b:]
# n is a sentinel for the omitted second predecessor, not a real task.
s=s.replace('if(sel.pick==prev)b=sel.next;', 'if(prev<n&&sel.pick==prev)b=sel.next;')
Path('three.cpp').write_text(s)
