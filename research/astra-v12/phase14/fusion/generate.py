#!/usr/bin/env python3
"""V14 independent precommitted blind suite: 12 targeted chains and 24 ordinary old-template draws."""
import argparse, csv, hashlib, importlib.util, json, os, secrets, sys
from pathlib import Path
BASE=Path(__file__).resolve().parent
ROOT=BASE.parent.parent
for s in ("OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[s]="1"
import numpy as np

def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[name]=mod
    spec.loader.exec_module(mod)
    return mod
chain=load('v13_chain_generator',ROOT/'phase13/make_bench_data.py')
old=chain.mod
ordinary=load('v12_base_generator',ROOT/'phase12/make_bench_data.py')
# Each exact chain count occurs four times; breadth is intentionally harder
# than V13. Window radius and random edge rate specified before any cases.
# n, k, window, cross-edge rate, near-Smith budget, reserve,
# equal token/fee ratio, reward mode
CHAIN_DESIGN=[
    (75,2,'full',0.,False,.15,False,'corr'),
    (500,2,'full',.02,False,.20,False,'spike'),
    (450,2,'medium',.55,True,.00003,False,'corr'),
    (500,2,'narrow',.60,True,.00001,False,'paired'),
    (300,3,'narrow',.8,True,.00002,False,'corr'),
    (500,3,'full',.0,False,.28,False,'range'),
    (500,3,'wide',.10,False,.13,False,'paired'),
    (500,3,'narrow',1.80,True,.00002,False,'corr'),
    (250,4,'narrow',1.10,True,.00003,False,'corr'),
    (240,4,'wide',.10,False,.12,False,'corr'),
    (500,4,'medium',1.50,False,.28,True,'range'),
    (500,4,'narrow',1.10,True,.00001,False,'paired'),
]
# Three ordinary strata across old V1/V2/V3. Fixed, not conditioned on scores.
ORDINARY_DESIGN={
    'V1':(1,2,3,5,16,19,20,22),
    'V2':(3,4,6,8,12,13,17,22),
    'V3':(3,4,9,12,15,18,22,23)
}
SECRET=Path('/tmp/astra14_blind_seed_2734871.bin')
COMMITMENT=BASE/'blind_seed_commitment.txt'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def make_cases(key):
    # Independence is achieved through entirely new random key. Cases are
    # generated with frozen V13 utility but receive V14-specific labels.
    for i,d in enumerate(CHAIN_DESIGN,1):
        b,w,m=chain.generate_case(key,i,d)
        m['case']=f'CF-{i:02}';m['group']='v14-chain';m['role']='blind-chains'
        yield b,w,m
    for group,ids in ORDINARY_DESIGN.items():
        for b,w,m in ordinary.selected(key,'OF-'+group,group,ids,'blind-ordinary'):
            yield b,w,m

def emit(dest,cases):
    ordinary.emit(dest,cases)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode',choices=['commit','blind'])
    ap.add_argument('--secret',type=Path,default=SECRET)
    ap.add_argument('--dest',type=Path)
    ap.add_argument('--freeze',type=Path)
    a=ap.parse_args()
    if a.mode=='commit':
        if COMMITMENT.exists() or a.secret.exists():raise FileExistsError("Already committed")
        fd=os.open(a.secret,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600)
        with os.fdopen(fd,'wb') as fp: fp.write(secrets.token_bytes(32))
        with COMMITMENT.open('x') as fp:fp.write(sha(a.secret)+'\n')
        print('New blind seed committed:',COMMITMENT.read_text().strip())
        return
    if not a.dest or not a.freeze:ap.error("need --dest and --freeze")
    if a.dest.exists():raise FileExistsError(a.dest)
    from harness import verify_frozen
    f=json.loads(a.freeze.read_text())
    verify_frozen(f)
    if f['blind_seed_commitment']!=sha(a.secret):raise RuntimeError('seed mismatch')
    cases=list(make_cases(a.secret.read_bytes()))
    actual={m['sha256'] for _,_,m in cases}
    if len(actual)!=len(cases):raise RuntimeError('duplicate in V14 blind suite')
    historic={}
    for q in (ROOT/'phase12',ROOT/'phase13',ROOT/'old',ROOT/'phase14'/'benchmark',ROOT/'phase14'/'tide'):
        for mf in sorted(q.rglob('manifest.csv')):
            with mf.open() as fp:
                rr=list(csv.DictReader(fp))
            hits=actual.intersection(r.get('sha256','') for r in rr)
            if hits:raise RuntimeError(f'known input collision {mf}: {hits}')
            historic[str(mf.relative_to(ROOT))]=dict(rows=len(rr),sha256=sha(mf))
    emit(a.dest,cases)
    (a.dest/'disjointness_audit.json').write_text(json.dumps(
       dict(new_inputs=len(actual),prior_manifests=historic,overlaps=0),indent=2)+'\n')
    (a.dest/'blind_seed_revealed.txt').write_text(a.secret.read_bytes().hex()+'\n')
    (a.dest/'freeze.json').write_bytes(a.freeze.read_bytes())
    print('Generation finished: candidate freeze preserved',sha(a.freeze))

if __name__=='__main__':main()
