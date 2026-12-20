#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>
// Nat and logLower are retained from the supplied AstraStar exact checker.
namespace astra_exact_compare {
using namespace std;
using Z=__int128_t;
using U=__uint128_t;
struct Nat{
    vector<uint32_t> d;
    explicit Nat(U x=0){while(x){d.push_back(uint32_t(x));x>>=32;}}
    void shift(size_t bits){
        if(!d.empty())d.insert(d.begin(),bits/32,0);
    }
    void add(const Nat &r){
        uint64_t carry=0;d.resize(max(d.size(),r.d.size()));
        for(size_t i=0;i<d.size();i++){
            uint64_t v=uint64_t(d[i])+carry+(i<r.d.size()?r.d[i]:0u);
            d[i]=uint32_t(v);carry=v>>32;
        }
        if(carry)d.push_back(uint32_t(carry));
    }
    void mul(uint64_t x){
        if(!x){d.clear();return;}
        U carry=0;
        for(auto &a:d){U v=U(a)*x+carry;a=uint32_t(v);carry=v>>32;}
        while(carry){d.push_back(uint32_t(carry));carry>>=32;}
    }
    void divSmall(uint64_t x){
        U rem=0;
        for(size_t k=d.size();k>0;--k){
            U v=(rem<<32)+d[k-1];d[k-1]=uint32_t(v/x);rem=v%x;
        }
        while(!d.empty()&&!d.back())d.pop_back();
    }
    int cmp(const Nat&r)const{
        if(d.size()!=r.d.size())return d.size()<r.d.size()?-1:1;
        for(size_t k=d.size();k>0;--k)if(d[k-1]!=r.d[k-1])return d[k-1]<r.d[k-1]?-1:1;
        return 0;
    }
};
// 0<=a/b<=1/3. Return floor-rounded terms of 2 atanh(a/b), scaled by
// 2^bits. Each odd power loses < 9/8 units (contraction factor <=1/9).
// The series remainder after bits/2 terms is <1 further unit.
Nat logLower(uint64_t a,uint64_t b,size_t bits){
    Nat term(a),ans;term.shift(bits);term.divSmall(b);
    for(size_t j=0;j<bits/2;j++){
        Nat t=term;t.divSmall(2*j+1);ans.add(t);
        term.mul(a*a);term.divSmall(b*b);
    }
    ans.mul(2);return ans;
}
// Ordered comparison for official bounds. 2 means unresolved at the current deadline/precision limit.
template<class Expired>
int compare(long long X1,Z J1,long long X2,Z J2,Z K,Expired expired){
 if(X1==X2){if(!X1||J1==J2)return 0;return J1<J2?1:-1;}
 if(!X1||!X2)return X1>X2?1:-1;
 if(X1<X2){int r=compare(X2,J2,X1,J1,K,expired);return r==2?2:-r;}
 const Z d=J1-J2;
 if(d<=0)return 1;
 const Z numerator=K*(X1-X2);
 if(numerator>=d*X1)return 1;
 if(numerator<=d*X2)return -1;
 long long y=X2;unsigned powers=0;
 while(y<=X1/2){y*=2;++powers;}
 for(size_t bits=96;bits<=1536;bits*=2){
   if(expired())return 2;
   Nat z=logLower(X1-y,X1+y,bits);
   if(powers){Nat two=logLower(1,3,bits);two.mul(powers);z.add(two);}
   Nat hi=z;
   hi.add(Nat(U(powers+1)*(5*(bits/2)+1)));
   Nat rhs{U(d)};rhs.shift(bits);
   z.mul(500000);z.mul(uint64_t(K/500000));
   hi.mul(500000);hi.mul(uint64_t(K/500000));
   if(z.cmp(rhs)>0)return 1;
   if(hi.cmp(rhs)<0)return -1;
 }
 return 2;
}
}
