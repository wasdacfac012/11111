from pathlib import Path
s=Path('../../bridge/bridge.cpp').read_text().replace('#include "../../src/io.hpp"','#include "../../../src/io.hpp"')
s=s.replace('double chain(){',Path('strengthened.inc').read_text()+'\ndouble chain(){')
s=s.replace('struct Label{','struct Label{conditional::Deltas z{};')
s=s.replace(' prepare();',' prepare(); if(!conditional::build(false))return 4;')
s=s.replace(' double t=sec();decode',' conditional::reprice(); double t=sec();decode')
s=s.replace('b.score+=sum-delay[j]+chainV[t+1][nxt[u]]+walk[t][u];','b.score+=conditional::advance(t,s.p,j,u,b.z)+walk[t][u];')
s=s.replace('double sum=0,delay[K]={};','').replace('       else if(guide)sum+=(delay[j]=chainV[t+1][u]);','')
assert s.count('conditional::')==4
Path('stronger.cpp').write_text(s)
