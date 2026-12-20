"""Add Walsh pair projections to the existing lattice data. No extra per-state scoring."""
from pathlib import Path
def patch(s):
    here=Path(__file__)
    core=here.with_name('rook.inc').read_text().split('    float rowCondition(')[0]
    item=here.with_name('chainmatch.inc').read_text()
    item=item[:item.index('   struct alignas(16) Picker')]+item[item.index('   void build('):]
    item=item[:item.index('      for(int i=0;i<2*n+2;i++)')]+item[item.index('      for(float &x:T.diff)'):]
    item=item[:item.index('   inline float change(')]+item[item.index('   void project('):]
    item=item.replace('/* table-code */',core).replace('struct ChainMatch','struct PairProjection')
    left=s.index('namespace fused_part3 {')
    right=s.index('vector<int> invoke(double budget',left)
    main=s[left:right]
    assert main.count('struct Explore{')==1
    main=main.replace('struct Explore{',item+'\nstruct Explore{')
    old='            market->install(*model[reverse],o);\n         }'
    assert main.count(old)==1
    main=main.replace(old,old+'''
         auto pairProjection=make_unique<PairProjection>();
         pairProjection->build(*model[reverse]);
         pairProjection->project(*model[reverse],model[reverse]->cold);''')
    return s[:left]+main+s[right:]
if __name__=='__main__':
    import sys
    Path(sys.argv[2]).write_text(patch(Path(sys.argv[1]).read_text()))
