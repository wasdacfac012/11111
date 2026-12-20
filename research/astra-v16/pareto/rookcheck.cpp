// Independently enumerate all partial row assignments, then use a subset zeta transform.
// Build with the generated flat branch on the include path as <rook.cpp>.
#include <bits/stdc++.h>
#define main route_solver
#include <rook.cpp>
#undef main
using namespace fused_part1;
using namespace fused_part1::routing;
using namespace fused_part1::slots;
using LD=long double;
mt19937_64 gen(5591109);
long long checks=0,mat=0,induced=0,forests=0,margins=0,blocks=0,direct=0;
double worst=0;
void require(bool truth){if(!truth)throw logic_error("partial matching mismatch");}
int main(int argc,char **argv){
 auto p=make_unique<Wave>(); auto &w=*p;
 int count=argc>1?stoi(argv[1]):320;
 for(int test=0;test<count;test++){
    n=1+test%8;
    if(test%10==9)n=15+gen()%12;
    if(test==count-1)n=500;
    int N=2*n+2;
    auto &f=w.startFlow;auto &t=w.T;
    w.eps=.012;
    for(int i=0;i<=n;i++){
       f.in[i]=f.out[i]=w.eps;
       w.outflow[i].clear();w.inflow[i].clear();w.due[i]=i;
    }
    f.value=0;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
       if(i==j)continue;
       if(test%3==0){
          if(i!=j+1&&j!=i+1)continue;
       }else if(gen()%static_cast<unsigned>(n+1)>unsigned(1+test%4))continue;
       float a=(1+gen()%1000)/1000.f;
       f.out[i]+=a;f.in[j]+=a;
       w.outflow[i].push_back({j,a});w.inflow[j].push_back({i,a});
    }
    w.prepareRook();
    vector<vector<int>> all(t.nc);
    for(int a=0;a<N;a++)all.at(t.component[a]).push_back(a);
    vector<vector<LD>> phi(t.nc);
    for(int c=0;c<t.nc;c++){
       ++blocks;
       vector<int> row;vector<tuple<int,int,LD>> E;
       int k=all[c].size();require(k<=14&&k>=1);
       vector<LD> q(N,1);
       for(int x:all[c])if(x<=n){
          row.push_back(x);
          for(auto e:w.outflow[x]){
             int y=n+1+e.x;
             LD prob=e.w/max({1.f,f.out[x],f.in[e.x]});
             if(t.component[y]==c){
                E.emplace_back(x,y,prob);q[x]-=prob;q[y]-=prob;
             }
#ifdef CROSS
#endif
          }
       }
       require((int)E.size()>=k-1);
       bool tree=(int)E.size()==k-1;
       int full=(1<<k)-1;vector<LD> z(full+1),used(E.size());
       vector<int> sel;vector<int> sample;vector<LD> freeMass(6);
       for(int e=0;e<6;e++)sample.push_back(gen()&full);
       auto enumerate=[&](auto &&rec,int h,int busy,LD total)->void{
          if(h==(int)row.size()){
             ++mat;z[busy]+=total;
             for(int e:sel)used[e]+=total;
             for(int i=0;i<6;i++){
                bool cross=false;
                for(int e:sel){
                   auto [x,y,r]=E[e];int m=sample[i];
                   if(bool(m&t.id[x])!=bool(m&t.id[y])){cross=true;break;}
                }
                if(!cross)freeMass[i]+=total;
             }
             return;
          }
          rec(rec,h+1,busy,total);
          for(int e=0;e<(int)E.size();e++){
             auto [x,y,r]=E[e];if(x!=row[h]||(busy&t.id[y]))continue;
             sel.push_back(e);
             rec(rec,h+1,busy|t.id[x]|t.id[y],total*r*(1-r)/(q[x]*q[y]));
             sel.pop_back();
          }
       };
       enumerate(enumerate,0,0,1);
       for(int b=1;b<=full;b*=2)for(int mask=b;mask<=full;mask++)if(mask&b)z[mask]+=z[mask^b];
       if(tree){
          ++forests;
          for(int e=0;e<(int)E.size();e++){
             ++margins;require(fabsl(used[e]/z[full]-get<2>(E[e]))<1.e-10L);
          }
       }
       phi[c].resize(full+1);
       for(int mask=0;mask<=full;mask++){
          ++induced;LD cost=logl(z[mask]*z[full^mask]/z[full]);phi[c][mask]=cost;
          require(fabsl(cost-w.at(c,mask))<3.e-6L);
       }
       for(int i=0;i<6;i++){++direct;require(fabsl(logl(freeMass[i]/z[full])-w.at(c,sample[i]))<3.e-6L);}
    }
    vector<int> sequence(n);iota(sequence.begin(),sequence.end(),0);shuffle(sequence.begin(),sequence.end(),gen);
    w.r0.clear();w.r0.push_back(f);
    Mask rem{};for(int j=0;j<n;j++)rem.set(j);
    int prior=n;
    for(int h=0;h<n;h++){
       float initial=w.rowCondition(0,prior,rem);
       int chosen=sequence[h];
       for(int k=h;k<n;k++){
          int j=sequence[k];
          float est=initial+w.colCondition(0,prior,j,rem);
          vector<int> bits(t.nc);LD truth=0;
          for(int i=0;i<=n;i++){
             if(i<n&&rem.has(i))bits[t.component[i]]|=t.id[i];
             if(i==n||(rem.has(i)&&i!=j))bits[t.component[i+n+1]]|=t.id[i+n+1];
          }
          for(int c=0;c<t.nc;c++)truth+=phi[c][bits[c]];
#ifdef CROSS
          for(int i=0;i<=n;i++)for(auto e:w.outflow[i]){
             int b=n+1+e.x;
             if(t.component[i]==t.component[b])continue;
             if(bool(bits[t.component[i]]&t.id[i])==bool(bits[t.component[b]]&t.id[b]))continue;
             truth+=log1pl(-e.w/max({1.f,f.out[i],f.in[e.x]}));
          }
#endif
          worst=max(worst,double(fabsl(truth-est)));++checks;
          require(fabsl(truth-est)<3.e-5L*(1+n));
          if(j==chosen){
             w.r1.clear();w.copyFlow(0,prior,j,est);
             for(int c=0;c<t.nc;c++)require(w.r1[0].bits[c]==bits[c]);
          }
       }
       w.r0.swap(w.r1);prior=chosen;rem.reset(chosen);
    }
 }
 cout<<setprecision(10)<<"{\"cases\":"<<count<<",\"blocks\":"<<blocks<<",\"trees\":"<<forests<<",\"margins\":"<<margins
 <<",\"matchings\":"<<mat<<",\"all_masks\":"<<induced<<",\"direct\":"<<direct<<",\"transitions\":"<<checks
 <<",\"max_abs_err\":"<<worst<<"}\n";
}
