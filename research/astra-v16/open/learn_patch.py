"""Compile the learned signed quadratic potential into fused_part3."""
from pathlib import Path
def apply(source: str) -> str:
    i=source.find('namespace fused_part3 {')
    if i<0:i=0
    j=source.find('namespace fused_part4 {',i)
    if j<0:j=len(source)
    part=source[i:j]
    def change(x,y):
        nonlocal part
        assert part.count(x)==1,x
        part=part.replace(x,y)
    change('struct Explore{',Path(__file__).with_name('quad.inc').read_text()+'\nstruct Explore{')
    change('      f->compile(d);','''      if(previous&&!previous->node.empty()&&sec()<until-.080)
         make_unique<Quadratic>()->fit(d,*f,*previous);
      f->compile(d);''')
    return source[:i]+part+source[j:]
if __name__=='__main__':
    import sys
    Path(sys.argv[2]).write_text(apply(Path(sys.argv[1]).read_text()))
