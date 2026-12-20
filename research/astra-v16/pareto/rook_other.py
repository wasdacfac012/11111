"""Experimental transfer to the open (2) and tight (4) V15a branches."""
from pathlib import Path
import sys
def patch(source,branch):
    assert branch in (2,4)
    i=source.index(f'namespace fused_part{branch} {{')
    j=source.index('vector<int> invoke(double budget',i)
    s=source[i:j]
    def change(old,new):
        nonlocal s
        assert s.count(old)==1,old
        s=s.replace(old,new)
    a=s.index('    inline float rowCondition(')
    b=s.index('    // Fixed point for the tangent',a)
    s=s[:a]+Path(__file__).with_name('rook.inc').read_text()+s[b:]
    change('float out[M],in[M];float value;', 'uint16_t bits[2*M];float value; Remain(){}')
    change('Remain startFlow;', 'struct Seed: Remain {float out[M],in[M];} startFlow;')
    change('startFlow.value=0;', 'prepareRook();startFlow.value=0;')
    if branch==2:
        a=s.index('    inline void cheapPush(')
        b=s.index('    void filter()',a)
        s=s[:a]+'''    inline void cheapPush(int l,int x,int j,float cost,float rowPart){
        float gap=rowPart+colCondition(l,x,j,a0[l].rem);
        pc.push_back({l,j,cost+float(tau)*influence*gap,gap,cost});
    }
'''+s[b:]
        change('ins.cond+=colCondition(ins.parent,parent.last,ins.j,parent.rem);','')
    return source[:i]+s+source[j:]

if __name__=='__main__':
    p=Path(sys.argv[1]).read_text()
    branch=int(sys.argv[3])
    if 'base' not in sys.argv[4:]:p=patch(p,branch)
    if 'single' in sys.argv[4:]:
        i=p.index(f'namespace fused_part{branch} {{')
        j=p.index('vector<int> invoke(double budget',i)
        p='#include <bits/stdc++.h>\n#include <immintrin.h>\nusing namespace std;\n'+p[i:j]+'''
}
int main(int argc,char**argv){
 using namespace fused_partXX;
 routing::AstraTextReader f;if(!f.load()||!f.finish())return 2;
 int ret=entry(argc,argv);if(ret)return ret;
 for(int x:routing::ans)cout<<x+1<<" ";cout<<"\\n";
 return 0;
}
'''.replace('XX',str(branch))
    if 'one' in sys.argv[4:]:
        p=p.replace('trial<40&&','trial<1&&').replace('trial<20&&','trial<1&&')
    Path(sys.argv[2]).write_text(p)
