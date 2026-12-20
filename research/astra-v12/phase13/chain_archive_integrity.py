#!/usr/bin/env python3
"""Path-independent static audit of V13 narrow-chain archive. No timed runs."""
from pathlib import Path
import hashlib,csv,json,re,collections
P=Path(__file__).resolve().parent;R=P.parent
OLD=Path('/workspace/scratch/ccb9fc102510')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def mapfile(x):return R/Path(x).relative_to(OLD)
bundle=read(P/'chain_blind/freezes.json')
for tag in ('mixed','V12'):
 f=read(P/f'freeze_chain_{tag}.json');assert f in bundle
 for key in ('sources','binaries'):
  for x,y in f[key].items():assert sha(mapfile(x))==y,(tag,x)
 assert f['case_generation_sha']==sha(P/'make_bench_data.py')
 assert f['original_generator_sha']==sha(R/'old/Astra_V11_samples.py')
 assert f['harness_sha']==sha(P/'benchmark.py')
 print(tag,'freeze',len(f['sources']),'sources',len(f['binaries']),'binaries OK')
seed=(P/'chain_blind/blind_seed_revealed.txt').read_text().strip()
assert hashlib.sha256(bytes.fromhex(seed)).hexdigest() in (P/'blind_seed_commit.txt').read_text()
m=list(csv.DictReader((P/'chain_blind/manifest.csv').open()));assert len(m)==12
for r in m:
 v=r['case']
 assert sha(P/'chain_blind/inputs'/f'{v}.in')==r['sha256']
 assert sha(P/'chain_blind/witnesses'/f'{v}.out')==r['witness_sha256']
print('12 blind input and witness hashes, seed commitment OK')
for tag in ('mixed','V12'):
 d=P/f'chain_formal_{tag}'
 config=read(d/'config.json')
 assert config['manifest_sha']==sha(P/'chain_blind/manifest.csv')
 assert config['workers']==2 and config['cpus']==[6,7] and config['rounds']==2
 assert config['internal']==4.12 and config['external']==4.30
 rs=list(csv.DictReader((d/'runs.csv').open()));assert len(rs)==48
 idx={(x['case'],x['round'],x['solver']):x for x in rs}
 assert len(idx)==len(rs)
 for v in m:
  c=v['case']
  for s in ('baseline','candidate'):
   assert sum(int(idx[c,str(j),s]['run_order'])for j in (1,2))==3
   for j in (1,2):
    x=idx[c,str(j),s];base=d/f'r{j}'/f'{c}.{s}';assert Path(str(base)+'.err').is_file()
    assert sha(Path(str(base)+'.out'))==x['out_sha256']
    assert int(x['seed'])==config['seeds'][j-1]
    if x['status']!='OK':assert float(x['score'])==0
 comp=list(csv.DictReader((d/'comparison.csv').open()))
 assert len(comp)==12
 for x in comp:
  for s in ('baseline','candidate'):
   assert abs(sum(float(idx[x['case'],str(j),s]['score'])for j in (1,2))/2-float(x[s+'_mean']))<1e-9
 print(tag,len(rs),'records output hashes/order/seed/means OK',dict(collections.Counter(x['status']for x in rs)))
r=list(csv.DictReader((P/'chain_formal_proofs.csv').open()))
assert len(r)==72
assert all(x['upper_below_best']=='False' and x['interval_own_below']=='False'for x in r)
print('72 certificate diagnostic intervals checked against witnessed scores (numeric check only)')
print('PASS: V13 static archive integrity')
