"""Rebuild the exact 25 public inputs from a pinned generator supplied as public_gen.py."""
from pathlib import Path
from bench import sha
assert sha('public_gen.py')=='f940b3326ebacada9663e04a31463606e5947aeb108438efc29e4e945a30e3b2'
import public_gen as public
assert public.MASTER_SEED==20262291
folder=Path('dev')
folder.mkdir(exist_ok=True)
for spec in public.TEST_SPECS:
    name=folder/f"{spec['id']:02}_{spec['family']}_{spec['N']}.in"
    if not name.exists():
        data,_,_=public.generate_instance(spec)
        name.write_bytes(data.encode())
for line in Path('fixed.sha256').read_text().splitlines():
    checksum,name=line.split()
    assert sha(name)==checksum,name
print('Verified all 25 checksums')
