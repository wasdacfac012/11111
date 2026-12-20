"""Patch only the project V15a equal-cost branch. Use patch(source_text)."""
from pathlib import Path

def patch(source):
    left=source.index('namespace fused_part1 {')
    right=source.index('vector<int> invoke(double budget',left)
    body=source[left:right]
    a=body.index('    // Delete an assigned row and column')
    b=body.index('    alignas(64) float votes',a)
    body=body[:a]+Path(__file__).with_name('rook.inc').read_text()+body[b:]
    for old,new in (
        ('float out[M],in[M];float value; Remain(){}','uint16_t bits[2*M];float value; Remain(){}'),
        ('Remain startFlow;', 'struct Seed: Remain {float out[M],in[M];} startFlow;'),
        ('startFlow.value=0;', 'prepareRook();startFlow.value=0;')):
        assert body.count(old)==1, old
        body=body.replace(old,new)
    return source[:left]+body+source[right:]

if __name__=='__main__':
    import sys
    Path(sys.argv[2]).write_text(patch(Path(sys.argv[1]).read_text()))
