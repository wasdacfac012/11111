// For a partially fixed setting, derive every single-switch domain under
// Hamiltonian connectivity by finding one tour and testing interval crossings.
struct Support{
 static constexpr int B=1024;
 int f[2*N],cycle[2*N],lead[2*N],rank[2*N],orientation[N],forced[N];
 int lo[2*B],hi[2*B];
 int get(int x){while(lead[x]!=x){lead[x]=lead[lead[x]];x=lead[x];}return x;}
 bool run(const Board&v,const int*status){
    int length=2*n+2;
    for(int i=0;i<length;++i)f[i]=(i+1==length?0:i+1),cycle[i]=-1;
    for(int i=0;i<v.k;++i)if(status[i]==1)swap(f[v.l[i]],f[v.r[i]]);
    int cnt=0;
    for(int i=0;i<length;++i)if(cycle[i]<0){
        for(int h=i;cycle[h]<0;h=f[h])cycle[h]=cnt;
        lead[cnt]=cnt;cnt++;
    }
    int linked=1;
    for(int i=0;i<v.k;i++){
        forced[i]=status[i];orientation[i]=status[i];
        if(status[i]>=0)continue;
        int a=get(cycle[v.l[i]]),b=get(cycle[v.r[i]]);
        orientation[i]=(a!=b);
        if(a!=b){lead[a]=b;++linked;swap(f[v.l[i]],f[v.r[i]]);}
    }
    if(linked!=cnt)return false;
    int m=1;
    while(m<length)m*=2;
    for(int i=0,j=0;i<length;++i,j=f[j])rank[j]=i;
    fill_n(lo+m,m,length);fill_n(hi+m,m,-1);
    for(int i=0;i<v.k;i++)if(status[i]<0){
       int a=rank[v.l[i]],b=rank[v.r[i]];
       lo[m+a]=hi[m+a]=b;lo[m+b]=hi[m+b]=a;
    }
    for(int i=m-1;i;--i){lo[i]=min(lo[2*i],lo[2*i+1]);hi[i]=max(hi[2*i],hi[2*i+1]);}
    for(int i=0;i<v.k;i++)if(status[i]<0){
       int a=rank[v.l[i]],b=rank[v.r[i]];if(a>b)swap(a,b);
       int l=m+a+1,r=m+b;bool witness=false;
       while(l<r&&!witness){
          if(l&1){witness|=lo[l]<a||hi[l]>b;++l;}
          if(r&1){--r;witness|=lo[r]<a||hi[r]>b;}
          l/=2;r/=2;
       }
       if(!witness)forced[i]=orientation[i];
    }
    return true;
 }
};
