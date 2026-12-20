#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <utility>
#include <vector>
namespace astra_gap {
using I=int64_t;
template<class Expired>
std::vector<int> assignment(const std::vector<double>& w,int n,Expired expired){
 constexpr double inf=1e100;
 std::vector<double> u(n+1),v(n+1),d(n+1);
 std::vector<int> p(n+1),way(n+1);
 std::vector<char> used(n+1);
 for(int i=1;i<=n;++i){
  if(expired())return {};
  p[0]=i;int j=0;
  std::fill(d.begin(),d.end(),inf);std::fill(used.begin(),used.end(),0);
  do{
   used[j]=1;int src=p[j],best=-1;double delta=inf;
   for(int b=1;b<=n;++b)if(!used[b]){
    double value=w[(src-1)*n+b-1];
    if(std::isfinite(value)){double z=value-u[src]-v[b];if(z<d[b]){d[b]=z;way[b]=j;}}
    if(d[b]<delta){delta=d[b];best=b;}
   }
   if(best<0)return {};
   for(int b=0;b<=n;++b){if(used[b]){u[p[b]]+=delta;v[b]-=delta;}else if(d[b]<inf)d[b]-=delta;}
   j=best;
  }while(p[j]);
  do{int a=way[j];p[j]=p[a];j=a;}while(j);
 }
 std::vector<int> a(n);for(int j=0;j<n;++j)a[j]=p[j+1]-1;return a;
}
inline std::vector<int> choose(const std::vector<int>& order,const std::vector<std::pair<int,int>>& edges,const std::vector<double>& priority){
 int n=order.size();std::vector<int> pos(n),rank(n),ans;std::vector<char> ban(n);
 for(int k=0;k<n;++k)pos[order[k]]=rank[k]=k;
 std::vector<std::vector<int>> conflict(n);
 for(auto [a,b]:edges){conflict[pos[a]].push_back(pos[b]);conflict[pos[b]].push_back(pos[a]);}
 std::stable_sort(rank.begin(),rank.end(),[&](int a,int b){return priority[a]>priority[b];});
 for(int k:rank)if(!ban[k]){ans.push_back(k);if(k)ban[k-1]=1;if(k+1<n)ban[k+1]=1;for(int h:conflict[k])ban[h]=1;}
 std::sort(ans.begin(),ans.end());return ans;
}
template<class Outputs,class Prices,class Lower,class Upper,class Gain,class Risk,class Expired>
bool improve(std::vector<int>& order,const std::vector<int>& rank,const Outputs& output,const Prices& price,const Lower& lo,const Upper& hi,const std::vector<std::pair<int,int>>& edges,I quality,I fixed,I budget,Gain gain,Risk risk,Expired expired,int solves=6){
 const int n=order.size(),m=rank.size();if(m<2||n<3||budget<=0||solves<1||expired())return false;
 std::vector<int> orig=order,pos(n),mobile(n,-1),l(n),r(n),is_gap(n);
 for(int k=0;k<n;++k){pos[orig[k]]=k;l[k]=lo[k];r[k]=hi[k];}
 for(int k=0;k<m;++k){if(rank[k]<0||rank[k]>=n||(k&&rank[k-1]+1>=rank[k]))return false;mobile[orig[rank[k]]]=k;is_gap[rank[k]]=1;}
 for(auto [a,b]:edges){if(mobile[a]>=0&&mobile[b]>=0)return false;if(mobile[a]>=0)r[a]=std::min(r[a],pos[b]-1);if(mobile[b]>=0)l[b]=std::max(l[b],pos[a]+1);}
 std::vector<I> before(n+1),after(n+1); I base=fixed;
 for(int k=0;k<n;++k){int i=orig[k];before[k+1]=before[k];if(!is_gap[k]){base+=before[k]*I(price[i]);before[k+1]+=output[i];}}
 for(int k=n-1;k>=0;--k)after[k]=after[k+1]+(is_gap[k]?0:I(price[orig[k]]));
 std::vector<I> surcharge(m*(m+1));const int stride=m+1;
 for(int a=0;a<m;++a)for(int b=a+1;b<m;++b){
  int i=orig[rank[a]],j=orig[rank[b]],x=a,y=b;
  I forward=I(output[i])*price[j],reverse=I(output[j])*price[i];
  if(forward>reverse){std::swap(forward,reverse);std::swap(x,y);}
  base+=forward;I w=reverse-forward;int threshold=x+1;
  surcharge[x*stride+threshold]+=w;surcharge[y*stride]+=w;surcharge[y*stride+threshold]-=w;
 }
 for(int a=0;a<m;++a)for(int b=1;b<m;++b)surcharge[a*stride+b]+=surcharge[a*stride+b-1];
 struct Parts{I g=0,r=0,c=0;};
 auto eval=[&](const std::vector<int>& a){Parts ans{0,0,fixed};I o=0;for(int k=0;k<n;++k){int i=a[k];ans.c+=o*price[i];o+=output[i];if(k){ans.g+=gain(a[k-1],i);ans.r+=risk(a[k-1],i);}}return ans;};
 auto score=[&](Parts p){return quality+p.g>0?std::log(static_cast<long double>(quality+p.g))-static_cast<long double>(p.c)/budget-static_cast<long double>(p.r)/500000.L:-1e100L;};
 Parts seed=eval(orig);if(seed.c>budget)return false;
 I H=std::max<I>(1,quality+seed.g);long double best=score(seed);
 std::vector<I> upper(m*m);std::vector<double> link(m*m),weight(m*m); I touch=base;
 for(int a=0;a<m;++a){int i=orig[rank[a]];for(int b=0;b<m;++b){
  int k=rank[b],t=a*m+b;
  upper[t]=before[k]*I(price[i])+I(output[i])*after[k+1]+surcharge[a*stride+b];
  if(a==b)touch+=upper[t];
  if(k<l[i]||k>r[i]){link[t]=INFINITY;continue;}
  I g=0,h=0;
  if(k){g+=gain(orig[k-1],i);h+=risk(orig[k-1],i);}
  if(k+1<n){g+=gain(i,orig[k+1]);h+=risk(i,orig[k+1]);}
  link[t]=-double(g)/H+double(h)/500000.;
 }}
 if(touch!=seed.c)return false;
 bool changed=false;double a=1.,b=0.;bool bracket=false;
 for(int attempt=0;attempt<solves&&!expired();++attempt){
  double eta=attempt==0?1.:attempt==1?0.:bracket?(a+b)*0.5:std::min(16384.,a*4.);
  if(attempt==solves-1&&attempt>=3&&!bracket)eta=16384.;
  for(int x=0;x<m;++x)for(int y=0;y<m;++y){int k=x*m+y;weight[k]=link[k]+eta*double(upper[k]-upper[x*m+x])/budget;}
  auto p=assignment(weight,m,expired);if(p.empty())break;
  I ub=base;auto candidate=orig;
  for(int y=0;y<m;++y){candidate[rank[y]]=orig[rank[p[y]]];ub+=upper[p[y]*m+y];}
  Parts s=eval(candidate);if(s.c>ub)return changed;
  long double q=score(s);
  if(s.c<=budget&&q>best+1e-15L){
   for(int k=0;k<n;++k)pos[candidate[k]]=k;
   bool ok=true;
   for(int k=0;k<n;++k)ok&=l[candidate[k]]<=k&&k<=r[candidate[k]];
   for(auto [i,j]:edges)ok&=pos[i]<pos[j];
   if(ok){order.swap(candidate);best=q;changed=true;}
  }
  if(attempt==0){if(ub<=budget){b=1.;bracket=true;}else a=1.;}
  else if(attempt==1){if(ub<=budget)break;if(bracket)a=0.;}
  else if(ub<=budget){b=eta;bracket=true;}else a=eta;
 }
 return changed;
}
}
