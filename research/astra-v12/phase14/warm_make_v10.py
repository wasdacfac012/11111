#!/usr/bin/env python3
"""Mechanical own-baseline instrumentation: checkpoint at real accepted witness,
 optional warm, repair one hardcoded stage deadline for shortened invocations."""
from pathlib import Path
P=Path(__file__).resolve().parent
s=(P.parent/'phase12/baseline_V10_instrumented.cpp').read_text()
def replace(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a))
 s=s.replace(a,b)
replace('zB au,aE;S zE,al;bool readProblem()',
'''zB au,aE;S zE,al;std::string warm_checkpoint_file;
void warm_checkpoint(){
 if(warm_checkpoint_file.empty()||au.aw>aB||zE.size()!=size_t(n))return;
 std::string tmp=warm_checkpoint_file+".tmp";
 FILE* f=fopen(tmp.c_str(),"w");if(!f)return;
 bool ok=true;
 for(int k=0;k<n;k++)if(fprintf(f,"%d%c",zE[k]+1,k+1==n?'\\n':' ')<0)ok=false;
 if(fclose(f)!=0)ok=false;
 if(ok)rename(tmp.c_str(),warm_checkpoint_file.c_str());
}
bool readProblem()''')
replace('if(v.Yf(au)){au=v;zE=W;','if(v.Yf(au)){au=v;zE=W;warm_checkpoint();')
replace('if(!readProblem())return 0;search();',
'''if(!readProblem())return 0;
if(argc>4)warm_checkpoint_file=argv[4];
if(argc>5&&std::string(argv[5])!="-"){
 std::ifstream f(argv[5]);S w(n);bool ok=true;
 for(int&u:w){if(!(f>>u)||u<1||u>n){ok=false;break;}--u;}
 std::string extra;if(ok&&!(f>>extra)&&aZ(w).aw<=aB)bs(w);
}
search();''')
# Original hard-coded subphase deadlines (could consume 4.2 s inside 2.5 s stage).
replace('z<2&&yy()<4.2-.09','z<2&&yy()<min(4.2,bA-.02)-.09')
replace('C Yp=z?4.20:3.92;','C Yp=z?min(4.20,bA-.02):min(3.92,bA-.02);')
# C++17 mechanical two bit operations with same zero behavior.
shim=(P.parent/'phase13/baseline_V47_cxx17.cpp').read_text().split('namespace astra17compat {',1)[1].split('\n#define I int',1)[0]
s=s.replace('using namespace std;','using namespace std;\nnamespace astra17compat {'+shim,1)
s=s.replace('bit_cast<uint64_t>(zb)','astra17compat::bit_cast<uint64_t>(zb)').replace('countr_zero(x)','astra17compat::countr_zero(x)').replace('countr_zero(yK)','astra17compat::countr_zero(yK)').replace('countr_zero(bits)','astra17compat::countr_zero(bits)')
(P/'warm_v10.cpp').write_text(s)
