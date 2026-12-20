// Decremental transshipment sets. Reverse Floyd insertion stores only changes.
// Missing later updates after the memory ceiling merely weaken the relaxation.
struct Calendar{
 struct Change{unsigned short i,j;int prev;};
 static constexpr size_t quota=4600000;
 vector<Change> log;
 int order[Max],partner[Max],next=0;
 int stop[Max+1];bool reverse,slots;
 void build(Travel&t,bool rev,bool position){
   reverse=rev;slots=position;next=0;
   log.clear();log.reserve(quota);
   for(int i=0;i<=n;++i){
      t.cl[i]=i;partner[t.root[i]]=i;
      for(int j=0;j<=n;j++)
         t.d[i][j]=(position||rev)?t.orig[j][i]:t.orig[i][j];
   }
   if(position){
     for(int h=0;h<n;h++)order[h]=t.root[rev?n-1-h:h];order[n]=t.root[n];
   }else{
     int rank[Max];rank[n]=n;
     for(int h=0;h<n;++h)rank[timetable.root[rev?n-1-h:h]]=h;
     iota(order,order+n+1,0);
     auto pred=[&](int i){return min(rank[i],rank[partner[i]]);};
     stable_sort(order,order+n+1,[&](int a,int b){return pred(a)<pred(b);});
   }
   bool record=true;
   for(int h=n;h>=0;--h){
      elapsed();int k=order[h];
      if(log.size()+size_t(n+1)*(n+1)>quota)record=false;
      stop[h]=record?int(log.size()):-1;
      for(int i=0;i<=n;++i){
         int z=t.d[i][k];if(z==Travel::ceiling)continue;
         for(int j=0;j<=n;++j){
            int v=z+t.d[k][j];
            if(v<t.d[i][j]){
               if(record)log.push_back({uint16_t(i),uint16_t(j),t.d[i][j]});
               t.d[i][j]=v;
            }
         }
      }
   }
 }
 void pop(Travel&t){
   assert(next<=n&&stop[next]>=0);
   while(log.size()>size_t(stop[next])){
      auto w=log.back();log.pop_back();t.d[w.i][w.j]=w.prev;
   }
   ++next;
 }
 template<class Frontier>
 bool update(Travel&t,int level,const Frontier&front){
   int old=next;
   if(slots){
      while(next<level&&stop[next]>=0)pop(t);
   }else{
      while(next<=n&&stop[next]>=0){
         int i=order[next],j=partner[i];if(reverse)swap(i,j);
         bool both=false;
         for(auto&s:front){
            bool row=i==n?s.tail==n:(!s.used[i]||i==s.tail);
            bool col=j==n||!s.used[j];
            if(row&&col){both=true;break;}
         }
         if(both)break;
         pop(t);
      }
   }
   return old!=next;
 }
} contactCalendar,positionCalendar;

// The graph on terminal pairs need not satisfy the triangle inequality.
// When a new imbalance cancels an existing one, its zero assignment is forced.
struct Live{
 static constexpr int W=Max/2+3;
 int k=0;L total=0;
 short s[W],d[W],go[W];int u[W],v[W],newU[W],newV[W],force=-1;
 void repair(const Travel&t){
   int match[W],back[W],todo[W],rc[W],active[W]{};
   int num=0;
   for(int j=0;j<k;++j){
      if(t.d[s[j]][d[j]]==u[j]+v[j])match[j]=j;
      else match[j]=-1,todo[num++]=j;
   }
   if(!num)return;
   for(int h=0;h<num;h++){
      int i=todo[h],target=-1;
      fill_n(rc,k,1000000000);
      match[k]=i;int j=k;
      do{
         int source=match[j],z=-1;
         active[j]=h+1;
         int best=1000000000;
         const int *row=t.d[s[source]];
         for(int p=0;p<k;p++)if(active[p]!=h+1){
            int r=row[d[p]]-u[source]-v[p];
            if(r<rc[p])rc[p]=r,back[p]=j;
            if(rc[p]<best)best=rc[p],z=p;
         }
         assert(z>=0&&best>=0);
         for(int p=0;p<k;p++){
           if(active[p]==h+1)u[match[p]]+=best,v[p]-=best;
           else rc[p]-=best;
         }
         u[i]+=best;j=z;
      }while(match[j]>=0);
      do{int prev=back[j];match[j]=match[prev];j=prev;}while(j!=k);
   }
   int ss[W],uu[W];total=0;
   for(int i=0;i<k;i++){
      ss[i]=s[match[i]];uu[i]=u[match[i]];total+=uu[i]+v[i];
   }
   copy_n(ss,k,s);copy_n(uu,k,u);
 }
 void prepare(const Travel&t,int x){
    int reduced[W],id[W];force=-1;
    for(int i=0;i<k;i++)if(s[i]==x)force=i;
    for(int i=0;i<k;i++){
       reduced[i]=(force<0||i==force?t.d[s[i]][x]:500000000)-u[i];
       go[i]=-1;id[i]=i;
    }
    for(int h=0;h<k;h++){
       int z=h;
       for(int j=h+1;j<k;j++)if(reduced[id[j]]<reduced[id[z]])z=j;
       swap(id[h],id[z]);
       int p=id[h];
       newU[p]=reduced[p]+u[p];newV[p]=t.d[s[p]][d[p]]-newU[p];
       for(int j=h+1;j<k;j++){
          int i=id[j],val=t.d[s[i]][d[p]]-newV[p]-u[i];
          if(val<reduced[i])reduced[i]=val,go[i]=p;
       }
    }
 }
 int delta(const Travel&t,int b,int x,int *index=nullptr)const{
    int best=force<0?t.d[b][x]:500000000,z=-1;
    for(int i=0;i<k;i++){
       if(d[i]==b){best=-newV[i];z=i;break;}
       int val=t.d[b][d[i]]-newV[i];
       if(val<best)best=val,z=i;
    }
    if(index)*index=z;return best;
 }
 void cancel(int y){
    for(int i=0;i<k;i++)if(s[i]==y&&d[i]==y){
       --k;s[i]=s[k];d[i]=d[k];u[i]=u[k];v[i]=v[k];return;
    }
 }
 void extend(const Live&old,const Travel&t,int b,int x){
    int z;int extra=old.delta(t,b,x,&z);total=old.total+extra;
    k=old.k;copy_n(old.s,k,s);copy_n(old.d,k,d);copy_n(old.newU,k,u);copy_n(old.newV,k,v);
    int prev=k;s[k]=b;u[k]=extra;
    while(z>=0){d[prev]=old.d[z];v[prev]=old.newV[z];prev=z;z=old.go[z];}
    d[prev]=x;v[prev]=0;++k;cancel(x);if(x!=b)cancel(b);
    assert(k<W);
 }
};
