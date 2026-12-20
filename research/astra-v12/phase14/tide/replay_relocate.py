#!/usr/bin/env python3
"""Create post-reveal replication paths without changing original archive freeze."""
import argparse,hashlib,json,os,platform,shutil
from pathlib import Path
BASE=Path(__file__).resolve().parent;ROOT=BASE.parent.parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--dest',required=True,type=Path)
p.add_argument('--allow-rebuilt-binaries',action='store_true',help='record changed hashes when recompiling under another environment; NOT a fresh blind run')
a=p.parse_args();dest=a.dest.resolve()
if dest.exists():raise FileExistsError(dest)
f=json.loads((BASE/'freeze.json').read_text())
original_root=Path(f['cwd'])
def remap(s):return str(ROOT/Path(s).relative_to(original_root))if Path(s).is_absolute()else s
mismatch=[]
for tag in ('sources','binaries'):
    mapped={}
    for path,h in f[tag].items():
        new=remap(path)
        actual=sha(new)
        if actual!=h:
            if tag=='sources' or not a.allow_rebuilt_binaries:raise RuntimeError(f'{tag} mismatch {new} {actual} expected {h}')
            mismatch.append(dict(file=new,archived_sha256=h,recompiled_sha256=actual))
        mapped[new]=actual
    f[tag]=mapped
f['sources_extra']=[remap(x)for x in f['sources_extra']]
f['binaries_extra']=[remap(x)for x in f['binaries_extra']]
for entry in f['solvers'].values():
    entry['command']=[remap(s)for s in entry['command']]
f['cwd']=str(ROOT);f['machine']=platform.platform()
cpus=sorted(os.sched_getaffinity(0))
if len(cpus)!=f['workers']:raise ValueError('Use exactly four pinned CPUs as prior concurrency.')
f['cpus']=cpus
f['replay_not_independent_blind']=True
f['original_freeze_sha256']=sha(BASE/'freeze.json')
f['rebuild_differences']=mismatch
dest.mkdir(parents=True)
with (dest/'freeze_relocated.json').open('x')as fp:json.dump(f,fp,indent=2);fp.write('\n')
data=dest/'data';data.mkdir()
for x in ('inputs','witnesses','manifest.csv','blind_seed_revealed.txt','disjointness_audit.json'):
    (data/x).symlink_to(BASE/'blind'/x)
shutil.copyfile(dest/'freeze_relocated.json',data/'freeze.json')
print('REPLAY ONLY, seed already revealed; no new blind claim.')
print('Relocated hash differences in rebuilt binaries',len(mismatch))
print('To reproduce timed evaluation:',f'taskset -c {",".join(map(str,cpus))} python {BASE}/harness.py bench --data {data} --dest {dest}/results --freeze {dest}/freeze_relocated.json --workers 4 --rounds 2')
