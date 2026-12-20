#ifndef ASTRA_ROLLING_AFFINE_HPP
#define ASTRA_ROLLING_AFFINE_HPP
#include "../phase12/pareto_envelope.hpp"
#include <bits/stdc++.h>
namespace rolling_affine {
using Z=__int128_t;using L=long long;
// Label has integer x,c,r. Safe sufficient compatibility c_a<=c_b.
// Incomplete callback interrupts only while forming independent endpoint
// table: leaves original vector unchanged (no destructive partial pruning).
template<class Label,class Poll>
bool filter(std::vector<Label>& z,L budget,L gmin,L gmax,Poll stop,uint64_t&cuts){
 if(z.size()<=1)return true;
 struct AF{Label l;Z ll,lh,hl,hh;};
 std::vector<AF> af;af.reserve(z.size());
 for(auto&l:z){
  if((af.size()&511)==0&&stop())return false;
  auto e=astra_pareto::exp_interval(l.c,l.r,budget);
  af.push_back({l,Z(l.x+gmin)*e.lo,Z(l.x+gmin)*e.hi,Z(l.x+gmax)*e.lo,Z(l.x+gmax)*e.hi});
 }
 std::sort(af.begin(),af.end(),[](const AF&a,const AF&b){
  if(a.l.c!=b.l.c)return a.l.c<b.l.c;
  if(a.ll!=b.ll)return a.ll>b.ll;return a.hl>b.hl;
 });
 std::vector<Z> key;key.reserve(af.size());for(auto&l:af)key.push_back(l.ll);
 std::sort(key.begin(),key.end(),std::greater<Z>());key.erase(std::unique(key.begin(),key.end()),key.end());
 std::vector<Z> fw(key.size()+1,-1);size_t keep=0;
 for(auto&l:af){
  int j=std::upper_bound(key.begin(),key.end(),l.lh,std::greater<Z>())-key.begin();
  Z h=-1;for(int i=j;i>0;i-=i&-i)h=std::max(h,fw[i]);
  if(h>=l.hh){++cuts;continue;}
  int zpos=std::lower_bound(key.begin(),key.end(),l.ll,std::greater<Z>())-key.begin()+1;
  for(int i=zpos;i<(int)fw.size();i+=i&-i)fw[i]=std::max(fw[i],l.hl);
  z[keep++]=l.l;
 }
 z.resize(keep);return true;
}
}
#endif
