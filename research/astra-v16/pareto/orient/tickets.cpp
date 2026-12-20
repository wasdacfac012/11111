// Offline export of nonnegative costs on strict precedence intervals.
#define PRINT_RIBBONS
#include "closure.hpp"
using namespace orientation;
int main(){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 auto q=make_unique<Quote>();q->setup(true);cerr<<q->base<<'\n';
}
