// Astra V17. Single-threaded dispatch for CF 2291A. One instance per process.
#include "core.hpp"
#include "kernel.hpp"
#include "pacing.hpp"
#include "engines/exact.hpp"
#include "engines/rolling.hpp"
#include "engines/general.hpp"
#include "engines/equal.hpp"
#include "engines/open.hpp"
#include "engines/chains.hpp"
#include "engines/tight.hpp"
#include "engines/windows.hpp"
#include "engines/budget.hpp"
#include "incumbent.hpp"
#include "adapters.hpp"
#include "profile.hpp"
#include "controller.hpp"
int main(int argc,char**argv){
  routing::AstraTextReader input;
  if(!input.load()||!input.finish())return 2;
  if(routing::n==1&&routing::Q==0)routing::Q=1;
  const double t=argc>1?clamp(atof(argv[1]),.10,4.10):4.10;
  uint64_t seed=argc>2?strtoull(argv[2],nullptr,10):15076213;
  control::Controller solver(t,seed?seed:15076213);
  try{solver.run();}catch(const std::exception& e){cerr<<e.what()<<'\n';}
  return solver.emit();
}
