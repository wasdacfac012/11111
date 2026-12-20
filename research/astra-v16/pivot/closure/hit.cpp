// Green matrix projection onto the first strict visit to one or more ordered chains.
// Standalone C++17, synthetic audit, no contest implementation dependencies.
#include <bits/stdc++.h>
using namespace std;
using D=long double;
using Vec=vector<D>;
using Matrix=vector<Vec>;
Matrix make(int n,int m){return Matrix(n,Vec(m));}
Matrix inv(Matrix a){
 int n=a.size();Matrix b=make(n,n);
 for(int i=0;i<n;i++)b[i][i]=1;
 for(int i=0;i<n;i++){
   int p=i;for(int j=i+1;j<n;j++)if(abs(a[j][i])>abs(a[p][i]))p=j;
   assert(abs(a[p][i])>1e-16L);swap(a[p],a[i]);swap(b[p],b[i]);
   D d=a[i][i];
   for(int j=0;j<n;j++)a[i][j]/=d,b[i][j]/=d;
   for(int k=0;k<n;k++)if(k!=i){
      D t=a[k][i];
      for(int j=0;j<n;j++)a[k][j]-=t*a[i][j],b[k][j]-=t*b[i][j];
   }
 }
 return b;
}
Matrix green(Matrix q){
 for(int i=0;i<(int)q.size();i++)for(int j=0;j<(int)q.size();j++)q[i][j]=(i==j)-q[i][j];
 return inv(q);
}
struct Projection{
 int n,m,width=1;
 vector<int> items,chain,base,len,step,tasks;
 Matrix hit;
 Vec miss;
 vector<Vec> tails;
 Projection(const Matrix&G,const vector<vector<int>>&members,int mask){
    n=G.size();tasks.resize(n,-1);
    for(int c=0;c<(int)members.size();c++)if(mask>>c&1){
        chain.push_back(c);base.push_back(items.size());len.push_back(members[c].size());
        step.push_back(width);width*=len.back()+1;
        for(int x:members[c])tasks[x]=items.size(),items.push_back(x);
    }
    m=items.size();Matrix a=make(m,m);
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)a[i][j]=G[items[i]][items[j]];
    Matrix b=inv(a);hit=make(n,m);miss.assign(n,1);
    for(int x=0;x<n;x++)for(int k=0;k<m;k++){
       D f=G[x][items[k]]-(x==items[k]);
       for(int j=0;j<m;j++)hit[x][j]+=f*b[k][j];
    }
    for(int x=0;x<n;x++)for(D y:hit[x])miss[x]-=y;
    tails=make(width,chain.size());
    for(int s=width-1;s>=0;s--)for(int k=0;k<(int)chain.size();k++){
       int a=s/step[k]%(len[k]+1);
       if(a)tails[s][k]=value(items[base[k]+a-1],s);
    }
 }
 int encode(const vector<int>&idx)const{
    int s=0;for(int k=0;k<(int)chain.size();k++)s+=step[k]*idx[chain[k]];return s;
 }
 D value(int x,int s)const{
    if(s==width-1)return miss[x];
    D y=0;
    for(int k=0;k<(int)chain.size();k++){
       int a=s/step[k]%(len[k]+1);
       if(a<len[k])y+=hit[x][base[k]+a]*tails[s+step[k]][k];
    }
    return y;
 }
};
struct Check{
 long long kernels=0,probes=0,suffix=0,perms=0;
 D err=0,masserr=0;
 void compare(const Matrix&q,const Projection&p){
    ++kernels;int n=q.size();Matrix h=make(n,p.m);
    // Direct summation over walks, stopping at their first selected vertex.
    for(int t=0;t<90;t++){
       Matrix g=make(n,p.m);
       for(int i=0;i<n;i++)for(int j=0;j<n;j++){
          int a=p.tasks[j];
          if(a>=0)g[i][a]+=q[i][j];
          else for(int y=0;y<p.m;y++)g[i][y]+=q[i][j]*h[j][y];
       }
       h.swap(g);
    }
    for(int x=0;x<n;x++)for(int j=0;j<p.m;j++){
       ++probes;err=max(err,abs(h[x][j]-p.hit[x][j]));
    }
    // Independent direct first-step recursion on the original walk. No first-hit matrix.
    Matrix a=make(p.width,n);
    for(int s=p.width-1;s>=0;s--){
       for(int iter=0;iter<90;iter++){
          Vec v(n);
          for(int i=0;i<n;i++){
             if(s==p.width-1)v[i]=1-accumulate(q[i].begin(),q[i].end(),D(0));
             for(int j=0;j<n;j++)if(p.tasks[j]<0)v[i]+=q[i][j]*a[s][j];
             for(int k=0;k<(int)p.chain.size();k++){
                int x=s/p.step[k]%(p.len[k]+1);
                if(x<p.len[k]){
                   int j=p.items[p.base[k]+x];v[i]+=q[i][j]*a[s+p.step[k]][j];
                }
             }
          }
          a[s].swap(v);
       }
       for(int i=0;i<n;i++)++suffix,masserr=max(masserr,abs(a[s][i]-p.value(i,s)));
    }
 }
};
int main(){
 mt19937 z(75221081);Check audit;D quality[4]{};int exact[4]{};
 constexpr int cases=48;
 for(int run=0;run<cases;run++){
    int k=2+run%2,n=3*k,start=n;
    vector<vector<int>> c(k);
    for(int i=0;i<n;i++)c[i%k].push_back(i);
    Matrix q=make(n+1,n+1);
    for(int i=0;i<=n;i++){
       for(int j=0;j<n;j++)if(i!=j)q[i][j]=1+z()%99;
       D s=accumulate(q[i].begin(),q[i].end(),D(0));
       for(int j=0;j<n;j++)q[i][j]*=.65L/s;
    }
    Matrix g=green(q);
    vector<Projection> a;
    for(int b=0;b<(1<<k);b++){
       a.emplace_back(g,c,b);
       if(b)audit.compare(q,a.back());
    }
    D all=0,opt=0;vector<int> idx(k);
    function<void(int,int,D)> rec=[&](int x,int depth,D prob){
       if(depth==n){++audit.perms;all+=prob*.35L;opt=max(opt,prob*.35L);return;}
       for(int u=0;u<k;u++)if(idx[u]<3){
          int y=c[u][idx[u]++];rec(y,depth+1,prob*q[x][y]);--idx[u];
       }
    };
    rec(n,0,1);assert(abs(all-a.back().value(n,0))<1e-15L);
    for(int mode=0;mode<4;mode++){
       fill(idx.begin(),idx.end(),0);D prob=1;int x=start;
       for(int t=0;t<n;t++){
          D best=-1;int pick=-1;
          for(int i=0;i<k;i++)if(idx[i]<3){
             int y=c[i][idx[i]++];D v=q[x][y];
             auto get=[&](int m){return a[m].value(y,a[m].encode(idx));};
             if(mode==1)for(int u=0;u<k;u++)v*=get(1<<u);
             if(mode==2){
                for(int u=1;u<k;u++)v*=get((1<<(u-1))|(1<<u));
                for(int u=1;u+1<k;u++)v/=get(1<<u);
             }
             if(mode==3)v*=get((1<<k)-1);
             if(v>best)best=v,pick=i;
             --idx[i];
          }
          int y=c[pick][idx[pick]++];prob*=q[x][y];x=y;
       }
       prob*=.35L;quality[mode]+=prob/opt;exact[mode]+=abs(prob/opt-1)<1e-12L;
    }
 }
 assert(audit.err<1e-14L&&audit.masserr<1e-14L);
 cout<<setprecision(11)<<"{\"cases\":"<<cases<<",\"kernels\":"<<audit.kernels<<",\"hits\":"<<audit.probes<<",\"suffixes\":"<<audit.suffix<<",\"orders\":"<<audit.perms<<",\"max_hit_error\":"<<audit.err<<",\"max_suffix_error\":"<<audit.masserr<<",\"methods\":[";
 for(int i=0;i<4;i++)cout<<(i?",":"")<<"{\"mean_fraction\":"<<quality[i]/cases<<",\"optimal\":"<<exact[i]<<"}";
 cout<<"]}\n";
}
