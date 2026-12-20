"""Generate an isolated V16c branch for a structurally invalid Smith permutation."""
from pathlib import Path
import hashlib,sys
d=Path(__file__).resolve().parent
base=d/'../v16c/Astra_V16c.cpp'
source=base.read_text()
assert hashlib.sha256(base.read_bytes()).hexdigest()=='09c5dda4fe48e0f578a62ad9691676080b2a323c41f7bc09527ba5eda8376376'
for f in ['weighted.hpp','chart.hpp','packing.inc']:
    assert (d/'../rotation'/f).read_bytes()==(d/'../v16c'/f).read_bytes()
variant=(d/'../rotation/non_smith.cpp').read_text()
body=variant[variant.index('namespace dag {'):variant.index('int main(')]
pos=source.index('namespace weight_trial {')
pre=source[:pos]
post=source[pos:]
old='    if(eval(s).bill>capB)return {};'
new='    if(eval(s).bill>capB){active=true;return dag::optimize(deadline,seed);}'
assert post.count(old)==1
Path(sys.argv[1]).write_text(pre+body+'\n'+post.replace(old,new))
