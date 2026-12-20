// Exact integer maximum-weight 2-AP oracle. Independent of the problem scorer.
#include "../phase12/incremental_assignment.hpp"
#include <fstream>
#include <iostream>
#include <string>
#include <memory>
using namespace astra_inc;
template<class V>void print(const V&v){for(auto z:v)std::cout<<z<<" ";std::cout<<"\n";}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::ifstream f(argv[1],std::ios::binary);int32_t n=0;
 f.read(reinterpret_cast<char*>(&n),sizeof(n));
 if(!f||n<1||n>500)return 3;
 try{
  auto A=std::make_shared<Matrix>(n+1),D=std::make_shared<Matrix>(n);
  f.read(reinterpret_cast<char*>(A->w.data()),A->w.size()*sizeof(I64));
  f.read(reinterpret_cast<char*>(D->w.data()),D->w.size()*sizeof(I64));
  if(!f)return 3;
  Assignment a,d;
  if(!a.solve(A)||!d.solve(D)){std::cerr<<"infeasible\n";return 4;}
  if(!a.valid()||!d.valid())return 5;
  std::cout<<a.score<<" "<<d.score<<"\n";
  print(a.mate);print(a.u);print(a.v);
  print(d.mate);print(d.u);print(d.v);
 }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 6;}
}
