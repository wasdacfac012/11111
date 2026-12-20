#include <bits/stdc++.h>
using namespace std;
namespace astra17compat {
template<class To,class From>
inline To bit_cast(const From& x) noexcept {
 static_assert(sizeof(To)==sizeof(From),"bit cast width");
 static_assert(std::is_trivially_copyable<To>::value&&std::is_trivially_copyable<From>::value,"bit cast trivial");
 To y; std::memcpy(&y,&x,sizeof(To)); return y;
}
template<class U> inline int countr_zero(U x) noexcept {
 static_assert(std::is_unsigned<U>::value,"unsigned bit count");
 static_assert(sizeof(U)<=sizeof(unsigned long long),"bit count width");
 if(!x)return std::numeric_limits<U>::digits;
 if constexpr(sizeof(U)<=sizeof(unsigned))return __builtin_ctz(static_cast<unsigned>(x));
 else return __builtin_ctzll(static_cast<unsigned long long>(x));
}
}

int main(){
 using U=uint64_t; std::mt19937_64 rng(160428091);
 long long cases=0;
 auto chk=[&](auto x){
  if (astra17compat::countr_zero(x)!=std::countr_zero(x)) std::abort();
  ++cases;
 };
 chk(uint64_t(0));chk(uint32_t(0));chk(uint16_t(0));chk(uint8_t(0));
 for(int i=0;i<(1<<16);++i)chk(uint16_t(i));
 for(int i=0;i<64;i++)chk(U(1)<<i);
 for(int i=0;i<1000000;i++){
  U x=rng();U y=x<<unsigned(i%64);
  chk(y);chk(static_cast<uint32_t>(y));
  double f=std::bit_cast<double>(x);
  if(astra17compat::bit_cast<U>(f)!=std::bit_cast<U>(f))std::abort();
  ++cases;
 }
 cout<<"PASS "<<cases<<" shim comparisons; including zero, arbitrary bit patterns and trailing-zero widths\n";
}
