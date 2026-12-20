// Initial whole permutation via prices of the adjacency relaxation. No external route.
#define CLOSURE_COMPRESS
#include "../../pareto/orient/closure.hpp"
#include "../../pareto/certmatch.hpp"
using namespace orientation;
using D=double;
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
 vector<vector<long double>> tails;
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
    for(int x=0;x<n;x++){
       for(D &y:hit[x]){y=max(y,0.);miss[x]-=y;}
       miss[x]=max(miss[x],1.e-30);
    }
    tails.assign(width,vector<long double>(chain.size()));
    for(int s=width-1;s>=0;s--)for(int k=0;k<(int)chain.size();k++){
       int a=s/step[k]%(len[k]+1);
       if(a)tails[s][k]=value(items[base[k]+a-1],s);
    }
 }
 int encode(const vector<int>&idx)const{
    int s=0;for(int k=0;k<(int)chain.size();k++)s+=step[k]*idx[chain[k]];return s;
 }
 long double value(int x,int s)const{
    if(s==width-1)return miss[x];
    long double y=0;
    for(int k=0;k<(int)chain.size();k++){
       int a=s/step[k]%(len[k]+1);
       if(a<len[k])y+=hit[x][base[k]+a]*tails[s+step[k]][k];
    }
    return y;
 }
};

struct Planner{
 vector<vector<int>> members;
 vector<Projection> single,duo;
 vector<int> axis,progress,trail;
 double temperature=0;
 void kernels(int mode){
    vector<int> incoming(n,-1),next(n,-1);
    for(int v:topo){
       vector<char> seen(n);
       auto dfs=[&](auto&& self,int x)->bool{
          for(int y:post[x])if(!seen[y]){
             seen[y]=1;
             if(incoming[y]<0||self(self,incoming[y])){incoming[y]=x;return true;}
          }
          return false;
       };
       dfs(dfs,v);
    }
    for(int i=0;i<n;i++)if(incoming[i]>=0)next[incoming[i]]=i;
    axis.resize(n);
    for(int i:topo)if(incoming[i]<0){
       members.emplace_back();
       for(int j=i;j>=0;j=next[j])axis[j]=members.size()-1,members.back().push_back(j);
    }
    int k=members.size();if(k>20)throw runtime_error("too many chains");
    progress.assign(k,0);temperature=100000./sqrt(n);
    Matrix Q=make(n+1,n+1);
    for(int i=0;i<=n;i++){
       double total=0;
       for(int j=0;j<n;j++)if(a.cost[i][j]<certmatch::inf){
          double gap=.001*(a.cost[i][j]-a.u[i]-a.v[j]);
          total+=Q[i][j]=exp(-gap/temperature);
       }
       if(total>0)for(double &z:Q[i])z*=n/((n+1.)*total);
    }
    Matrix G=green(Q);
    for(int i=0;i<k;i++)single.emplace_back(G,members,1<<i);
    if(mode==3||k<=1)return;
    Matrix W=make(k,k);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)W[axis[i]][axis[j]]+=Q[i][j]+Q[j][i];
    trail.push_back(0);int mask=1;
    while(int(trail.size())<k){
        int i=trail.back(),j=-1;
        for(int b=0;b<k;b++)if(!(mask>>b&1)&&(j<0||W[i][b]>W[i][j]))j=b;
        duo.emplace_back(G,members,(1<<i)|(1<<j));
        mask|=1<<j;trail.push_back(j);
    }
 }
 double message(int j,int mode){
    ++progress[axis[j]];
    auto logF=[&](const Projection& p){return double(log(max(1.e-2100L,p.value(j,p.encode(progress)))));};
    double result=0;
    if(mode==3||duo.empty())for(auto &p:single)result+=logF(p);
    else{
       for(auto &p:duo)result+=logF(p);
       for(int a=1;a+1<int(trail.size());a++)result-=logF(single[trail[a]]);
    }
    --progress[axis[j]];
    return result;
 }

 Quote q;
 certmatch::Table a;
 L start[Max]{},finish[Max]{},left[Max][Max]{},right[Max][Max]{};
 double H;
 void prepare(){
    H=max(1.,Q+90000.*(n-1));
    for(int i=0;i<n;i++)for(int k=0;k<n;k++){
       left[i][k]=q.D[k][i]+2*q.add[i][k];
       right[i][k]=q.D[i][k];
       start[i]+=right[i][k];finish[i]+=left[i][k];
    }
    a.n=n+1;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
       a.cost[i][j]=certmatch::inf;
       if(i==j)continue;
       L cost=0;
       if(i==n){if(Lo[j]!=0||q.past[j].any())continue;cost=start[j];}
       else if(j==n){if(Hi[i]!=n-1||q.future[i].any())continue;cost=finish[i];}
       else{
          int lo=max(Lo[i],Lo[j]-1),hi=min(Hi[i],Hi[j]-1);
          if(lo>hi||q.past[i][j]||(q.future[i]&q.past[j]).any())continue;
          cost=2*(q.D[i][j]+q.add[j][i]);
          Mask before=q.past[i]|q.past[j],after=q.future[i]|q.future[j];
          for(int x=0;x<n;x++)if(x!=i&&x!=j){
             L l=left[i][x]+left[j][x],r=right[i][x]+right[j][x];
             if(before[x]||Hi[x]<=lo+1)cost+=l;
             else if(after[x]||Lo[x]>=hi)cost+=r;
             else cost+=min(l,r);
          }
       }
       a.cost[i][j]=llround(1000.*(H*(max(0LL,cost)/(8.*capB)+arc[i][j].risk/500000.)-arc[i][j].gain));
    }
    if(!a.solve())throw logic_error("no assignment");
 }
 Seq route(int mode){
    Seq p;Quote::State s;s.start(q);
    int i=n;
    for(int t=0;t<n;t++){
       int due[Max]{},last=n-1,x=-1;
       for(int k=0;k<n;k++)if(!s.seen[k])++due[Hi[k]];
       for(int h=t,v=t;h<n;h++)if((v+=due[h])>h){last=h;break;}
       double best=1e100;
       for(int j=0;j<n;j++)if(!s.seen[j]&&Lo[j]<=t&&t<=Hi[j]&&Hi[j]<=last&&(q.past[j]&~s.seen).none()&&a.cost[i][j]<certmatch::inf){
          if(s.value+s.inc[j]>2*capB)continue;
          double loss=H*(s.inc[j]/(2.*capB)+arc[i][j].risk/500000.)-arc[i][j].gain;
          if(mode)loss+=(a.v[i]-a.v[j])*.001;
          if(mode>=3)loss-=temperature*message(j,mode);
          if(loss<best)best=loss,x=j;
       }
       if(x<0)return {};
       if(mode>=3)progress[axis[x]]++;s.take(q,x);p.push_back(x);i=x;
    }
    assert(2*eval(p).bill==s.value);
    return p;
 }
};
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 auto m=make_unique<Planner>();int mode=argc>1?atoi(argv[1]):2;
 m->q.setup(mode>=2);m->prepare();if(mode>=3)m->kernels(mode);
 Seq p=m->route(mode);
 cerr<<"chains="<<m->members.size()<<" links="<<m->q.links<<" flow="<<m->q.gain<<" directed="<<p.size()<<" sec="<<sec()<<"\n";
 if(p.empty()||eval(p).bill>capB)return 3;
 for(int x:p)cout<<x+1<<' ';cout<<'\n';
}
