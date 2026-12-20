#pragma once
#include "certmatch.hpp"
#include "../refund/rent.hpp"
namespace certprefix{
using namespace routing;using namespace routing::recover;
using certmatch::Table;using certmatch::L;
constexpr L scale=10000000000LL;
struct Certificate{
 Rent f;
 Table edge,slot;
 L quality=0;
 L reward(int i,int j)const{
    auto a=arc[i][j];
    return a.risk*(scale/500000)-(a.gain*scale+quality-1)/quality;
 }
 L half(I v)const{
    return L(W(min(v,unit*capB))*scale/(2*W(unit)*capB));
 }
 L bill(I v)const{return L(W(v)*scale/(W(unit)*capB));}
 bool make(L h,int block){
    assert(h>=10000 || n==1);
    quality=h;f.init();if(f.root>capB*unit)return false;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
       edge.cost[i][j]=f.usable(i,j)?reward(i,j)+half(f.edge[i][j]):certmatch::inf;
       if(i<n&&j<n)slot.cost[i][j]=Lo[j]<=i&&i<=Hi[j]?half(f.slot[i][j]):certmatch::inf;
    }
    return edge.build(n+1,block)&&slot.build(n,block);
 }
};
struct Prefix{
 Table::State edge,slot;
 State rent;
 int last;
 L fixed=0;
 void begin(const Certificate&d){
    edge=d.edge.root;slot=d.slot.root;
    last=n;rent.begin(d.f);
 }
 L price(const Certificate&d)const{
    return edge.bound()+slot.bound()+2*(fixed+d.bill(rent.bound));
 }
 L after(const Certificate&d,int t,int j,L step)const{
    return d.edge.query(edge,last,j)+d.slot.query(slot,t,j)+2*(fixed+d.reward(last,j)+d.bill(rent.bound+step));
 }
 void extend(const Certificate&d,int t,int j,L step){
    assert(step>=d.f.edge[last][j]&&step>=d.f.slot[t][j]);
    L was=price(d),next=after(d,t,j,step);
    assert(next>=was);
    fixed+=d.reward(last,j);
    d.edge.erase(edge,last,j);d.slot.erase(slot,t,j);
    last=j;rent.take(d.f,j,step);assert(price(d)==next);
 }
};
}
