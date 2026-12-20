#!/usr/bin/env python3
"""Only adapt C++20 bit operations in the V47 instrumented reference."""
from pathlib import Path
p=Path(__file__).resolve().parent
src=(p/'baseline_V47_instrumented.cpp').read_text()
a='#pragma GCC optimize("O3")\n'
shim='''// Mechanical C++17 compatibility; no search or scoring logic changed.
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
'''
edits=[(a,a+shim),('#define wH countr_zero','#define wH astra17compat::countr_zero'),
       ('bit_cast<wI>(zb)','astra17compat::bit_cast<wI>(zb)')]
for old,new in edits:
 assert src.count(old)==1,old
 src=src.replace(old,new)
out=p/'baseline_V47_cxx17.cpp'
assert not out.exists()
out.write_text(src)
