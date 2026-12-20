#!/usr/bin/env python3
"""Build standalone C++17 source containing only same-process calls.
Independent of frozen POSIX warm portfolio. No checkpoint file or fork.
"""
from pathlib import Path
P=Path(__file__).resolve().parent
root=P.parent
def head(s,k):
 assert s.count(k)==1,k
 return s.split(k,1)[0]
def change(s,a,b):
 assert s.count(a)==1,(a,s.count(a))
 return s.replace(a,b)
joint=(root/'old/AstraJoint.cpp').read_text()
# Keep original parser, exact helpers and certificates, drop CLI entry
joint=head(joint,'int main2(int argc,char**argv){')+'\n}\n'
env=(root/'phase12/pareto_envelope.hpp').read_text()
chain=(root/'phase13/AstraChainResource.cpp').read_text()
chain=chain[chain.index('namespace astra_chain {'):]
chain=head(chain,'int run(int argc,char**argv){')+'\n}\n'
# Conservative memory caps in the same-process prototype (V10 static tables
# and allocator pages can coexist with the exact graph).
chain=change(chain,'v.size()>240000','v.size()>180000')
chain=change(chain,'totalStates>850000','totalStates>600000')
chain=change(chain,'capLabels=360000,capTrace=2200000','capLabels=240000,capTrace=1500000')
chain=change(chain,'(32ULL<<20)','(24ULL<<20)')
roll=(P/'warm_rolling_frozen.cpp').read_text()
roll=roll[roll.index('namespace astra_rolling {'):]
roll=head(roll,'int run(int argc,char**argv){')+'\n}\n'
v10=(root/'phase12/baseline_V10_instrumented.cpp').read_text()
v10=head(v10,'}int main(int argc,char**argv)')+'\n}\n'
v10=change(v10,'namespace routing{','namespace warm_v10r{')
v10=change(v10,'const auto YL=Zi::now();','auto YL=Zi::now();')
v10=change(v10,'z<2&&yy()<4.2-.09','z<2&&yy()<min(4.2,bA-.02)-.09')
v10=change(v10,'C Yp=z?4.20:3.92;','C Yp=z?min(4.20,bA-.02):min(3.92,bA-.02);')
v10=change(v10,'aY=0.42;','aY=min(YK,0.42);')
v10=change(v10,'bit_cast<uint64_t>(zb)','astra17compat::bit_cast<uint64_t>(zb)')
for x in ('x','yK','bits'):
 v10=change(v10,f'countr_zero({x})',f'astra17compat::countr_zero({x})')
shim=(root/'phase13/baseline_V47_cxx17.cpp').read_text().split('namespace astra17compat {',1)[1].split('\n#define I int',1)[0]
driver=(P/'warm_single_driver.inc').read_text()
out='// Generated V14 single-process standalone research prototype.\n// Not formal frozen portfolio; see warm_single_README.md.\n#include <bits/stdc++.h>\n#include <sys/resource.h>\n#if defined(__GLIBC__)\n#include <malloc.h>\n#endif\nusing namespace std;\n'+'\nnamespace astra17compat {'+shim+'\n'+joint+'\n'+env+'\n'+chain+'\n'+roll+'\n'+v10+'\n'+driver
(P/'warm_single.cpp').write_text(out)
