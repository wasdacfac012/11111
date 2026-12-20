"""Apply inherited entropy prices only to the existing full-window branch."""
from pathlib import Path
def apply(source: str,part=2) -> str:
    assert part in (1,2)
    i=source.index(f'namespace fused_part{part} {{')
    j=source.index(f'namespace fused_part{part+1} {{',i)
    s=source[i:j]
    code=Path(__file__).with_name('fast.inc').read_text()
    def change(before,after):
        nonlocal s
        assert s.count(before)==1,before
        s=s.replace(before,after)
    if part==2:
        a=s.index('    inline float rowCondition(')
        b=s.index('    // Fixed point for the tangent',a)
        s=s[:a]+code+s[b:]
        change('startFlow.value=0;', 'fill_n(startFlow.in,n+1,1.f);startFlow.value=0;')
        a=s.index('        float rest=r0[l].in[j]')
        b=s.index('    void filter()',a)
        s=s[:a]+'''        float conditional=rowPart+reduced(l,j,a0[l].rem);
        pc.push_back({l,j,cost+float(tau)*influence*conditional,conditional,cost});
    }
'''+s[b:]
        change('ins.cond+=colCondition(ins.parent,parent.last,ins.j,parent.rem);','')
        change('float out[M],in[M];float value;\n','float out[M],in[M];float value; Remain(){}\n')
    else:
        a=s.index('    // Delete an assigned row')
        b=s.index('    alignas(64) float votes',a)
        s=s[:a]+code+'''
    inline float colCondition(int pos,int,int j,const Mask &m)const{
       return reduced(pos,j,m);
    }
'''+s[b:]
        change('prepareFlow();adjustRows();','prepareFlow();adjustRows();fill_n(r0[0].in,n+1,1.f);')
    return source[:i]+s+source[j:]
if __name__=='__main__':
    import sys
    src=apply(Path(sys.argv[1]).read_text())
    if '--flat' in sys.argv:src=apply(src,1)
    Path(sys.argv[2]).write_text(src)
