// Root-matching contraction. Distances may reuse intermediate vertices.
struct Travel {
 static constexpr int ceiling=100000000;
 int root[Max],cl[Max],d[Max][Max],orig[Max][Max];
 void load(const Model&m){
    for(int j=0;j<=n;++j){
       root[j]=m.matched[j];
       for(int i=0;i<=n;++i){
          double r=m.cost[i][j]-m.u[i]-m.v[j];
          d[i][root[j]]=int(clamp(floor(r),0.,double(ceiling)));
       }
    }
    memcpy(orig,d,sizeof orig);
#if defined(LIVE) && defined(SWIFT)
    return;
#endif
    for(int k=0;k<=n;k++)for(int i=0;i<=n;i++){
       if(!i)elapsed();int v=d[i][k];if(v>=ceiling)continue;
       for(int j=0;j<=n;j++)d[i][j]=min(d[i][j],v+d[k][j]);
    }
    for(int i=0;i<=n;i++){
       cl[i]=i;
       for(int j=0;j<i;j++)if(d[i][j]+d[j][i]==0){cl[i]=cl[j];break;}
    }
 }
 void flip(){for(int i=0;i<=n;i++)for(int j=0;j<i;j++)swap(d[i][j],d[j][i]);}
} road,timetable;
struct Shipment {
 static constexpr int W=Max/2+3;
 int k=0;L total=0;
 short s[W],d[W],go[W];int u[W],newU[W],newV[W];
 void prepare(const Travel&t,int end){
    int reduced[W],id[W];int x=t.cl[end];
    for(int i=0;i<k;i++){
       reduced[i]=t.d[s[i]][x]-u[i];go[i]=-1;id[i]=i;
    }
    for(int h=0;h<k;h++){
       int z=h;
       for(int j=h+1;j<k;j++)if(reduced[id[j]]<reduced[id[z]])z=j;
       swap(id[h],id[z]);
       int p=id[h];
       newU[p]=reduced[p]+u[p];newV[p]=t.d[s[p]][d[p]]-newU[p];
       for(int j=h+1;j<k;j++){
          int i=id[j],v=t.d[s[i]][d[p]]-newV[p]-u[i];
          if(v<reduced[i])reduced[i]=v,go[i]=p;
       }
    }
 }
 int delta(const Travel&t,int source,int end,int *index=nullptr)const{
    int b=t.cl[source],x=t.cl[end];int best=t.d[b][x],z=-1;
    for(int i=0;i<k;i++){
       int val=t.d[b][d[i]]-newV[i];
       if(val<best)best=val,z=i;
    }
    if(index)*index=z;return best;
 }
 void cancel(int y){
    int a=-1,b=-1;
    for(int i=0;i<k;++i){if(s[i]==y)a=i;if(d[i]==y)b=i;}
    if(a<0||b<0)return;
    d[b]=d[a];--k;s[a]=s[k];d[a]=d[k];u[a]=u[k];
 }
 void extend(const Shipment&old,const Travel&t,int source,int end){
    int b=t.cl[source],x=t.cl[end],z;
    int extra=old.delta(t,source,end,&z);total=old.total+extra;
    k=old.k;copy_n(old.s,k,s);copy_n(old.d,k,d);copy_n(old.newU,k,u);
    int prev=k;s[k]=b;u[k]=extra;
    while(z>=0){d[prev]=old.d[z];prev=z;z=old.go[z];}
    d[prev]=x;++k;cancel(x);if(x!=b)cancel(b);
    assert(k<W);
 }
};
