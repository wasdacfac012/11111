// Emit exact integers for an outward score bound, independently of construction.
#include "certprefix.hpp"
using namespace certprefix;
int main(){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 auto d=make_unique<Certificate>();
 L h=max(1LL,Q+60000LL*(n-1));
 if(!d->make(h,14))return 3;
 Prefix p;p.begin(*d);
 cout<<h<<" "<<Q<<" "<<n<<" "<<p.price(*d)<<" "<<scale<<"\n";
}
