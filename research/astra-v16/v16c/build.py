"""Build a standalone research candidate from the archived V16a C++17 source."""
from pathlib import Path
from sys import argv
root=Path(__file__).resolve().parent
def read(f):
    return (root/f).read_text()
def inject(s,old,new):
    assert s.count(old)==1,old
    return s.replace(old,new)
pieces=read('weighted.hpp').replace('#pragma once','')+'\n'+read('chart.hpp').replace('#pragma once','').replace('#include "packing.inc"',read('packing.inc'))
entry="""
namespace weight_trial {
using namespace routing;
Seq solve(double deadline,uint64_t seed,bool& active) {
    Seq s=topo;
    stable_sort(s.begin(),s.end(),[](int i,int j){return flip(job[i],job[j])>0;});
    if(eval(s).bill>capB)return {};
    {
        auto model=make_unique<weighted::Model>();
        model->solve(s,min(deadline-.35,sec()+1.65),720000,false);
        cerr<<"weighted entry "<<model->estimate<<" "<<model->price<<" "<<model->passes<<" "<<sec()<<"\\n";
        active=model->price>1.00001;
        if(!active)return {};
        s=model->answer;
    }
    if(sec()+.4<deadline-.42){
        auto model=make_unique<weighted::Model>();
        model->solve(s,deadline-.42,730000,true);
        cerr<<"weighted local "<<model->estimate<<" "<<model->price<<" "<<model->passes<<" "<<sec()<<"\\n";
        s=model->answer;
    }
    if(sec()+.03<deadline){
        auto chart=make_unique<restore::Chart>(seed);
        chart->run(s,deadline,5);
        s=chart->p;
        cerr<<"weighted packed "<<chart->changes<<" "<<chart->totalMoves<<" "<<chart->packedActions<<" "<<sec()<<"\\n";
    }
    return s;
}
}
"""
from chain_walsh_patch import patch
src=read('../v16b/Astra_V16b.cpp')
if '--no-chain' not in argv:src=patch(src)
src=inject(src,'namespace warm_single {',pieces+'\n'+entry+'\nnamespace warm_single {')
src=inject(src,' if(!proof&&mode!="survival"){',"""
 if(!proof&&mode!="survival"&&fused_dispatch::selected==4&&limit-routing::sec()>2.5){
   bool active=false;
   try{
     auto s=weight_trial::solve(limit-.09,seed,active);
     if(active&&!s.empty()&&take(s))mode="weighted";
   }catch(const bad_alloc&){}
#if defined(__GLIBC__)
   malloc_trim(0);
#endif
 }
 if(!proof&&mode!="survival"&&mode!="weighted"){
""")
Path(argv[1]).write_text(src)
