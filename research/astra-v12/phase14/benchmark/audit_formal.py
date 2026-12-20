#!/usr/bin/env python3
"""Post-run independent static audit; not part of solving or benchmark timing."""
import csv,json,re,hashlib,statistics
from pathlib import Path
from collections import Counter
BASE=Path(__file__).resolve().parent
D=BASE/'blind';F=BASE/'formal'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(path,rows):
    if not rows:return
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('x',newline='') as fp:
        w=csv.DictWriter(fp,cols,lineterminator='\n');w.writeheader();w.writerows(rows)
freeze=json.loads((BASE/'freeze.json').read_text())
assert (D/'freeze.json').read_bytes()==(BASE/'freeze.json').read_bytes()
for group in ('sources','binaries'):
    for path,h in freeze[group].items():assert sha(Path(path))==h,(group,path)
assert hashlib.sha256(bytes.fromhex((D/'blind_seed_revealed.txt').read_text().strip())).hexdigest()==freeze['blind_seed_commitment']
cfg=json.loads((F/'config.json').read_text())
assert cfg['cpus']==[6,7] and cfg['workers']==2 and cfg['rounds']==2 and cfg['internal']==4.12 and cfg['external']==4.30 and cfg['as_limit']==256*1024**2 and cfg['formal']
assert cfg['manifest_sha']==sha(D/'manifest.csv')
meta={r['case']:r for r in csv.DictReader((D/'manifest.csv').open())}
assert len(meta)==24
for c,m in meta.items():
    assert sha(D/'inputs'/f'{c}.in')==m['sha256']
    assert sha(D/'witnesses'/f'{c}.out')==m['witness_sha256']
rows=list(csv.DictReader((F/'runs.csv').open()))
assert len(rows)==120
seen={}
stages=[];certs=[]
for r in rows:
    c=r['case'];round_no=int(r['round']);tag=r['solver'];key=c,round_no,tag
    assert key not in seen
    seen[key]=r
    assert r['seed']==str(freeze['seeds'][round_no-1])
    o=F/f'r{round_no}'/f'{c}.{tag}.out'
    e=F/f'r{round_no}'/f'{c}.{tag}.err'
    if r['out_sha256']:assert sha(o)==r['out_sha256']
    if r['status']=='OK':
        assert float(r['wall_s'])<=4.30 and int(r['rss_kib'])<=262144 and int(r['returncode'])==0
        assert r['decimal_score_60digit']
        assert abs(float(r['decimal_score_60digit'])-float(r['score']))<=5.01e-10
    else:assert float(r['score'])==0
    if not e.exists():continue
    for line in e.read_text(errors='replace').splitlines():
        m=re.match(r'^(classifier|probe|first|second) ret=(-?\d+) killed=(\d+) wall=([\d.]+) cpu=([\d.]+) rss=(\d+)',line)
        if m:
            phase,ret,kill,wall,cpu,rss=m.groups()
            if int(ret)!=-1 or float(wall)>0:stages.append(dict(case=c,round=round_no,solver=tag,phase=phase,returncode=int(ret),killed=int(kill),wall_s=float(wall),cpu_s=float(cpu),rss_kib=int(rss),final_status=r['status']))
        if line.lstrip().startswith('{'):
            try:x=json.loads(line)
            except json.JSONDecodeError:continue
            if isinstance(x,dict) and 'proof'in x:certs.append(x|dict(case=c,round=round_no,solver=tag,solver_status=r['status'],actual_score=float(r['score'])))
for c,m in meta.items():
    tags=freeze['case_roles'][m['role']]
    assert set(s for a,_,s in seen if a==c)==set(tags)
    rr=[seen[c,i,t]for i in (1,2)for t in tags]
    assert len(set(r['cpu']for r in rr))==1
    for i in (1,2):
        assert sorted(int(seen[c,i,t]['run_order'])for t in tags)==list(range(1,len(tags)+1))
    for t in tags:
        assert sum(int(seen[c,i,t]['run_order'])for i in (1,2))==len(tags)+1
best={c:max(float(r['score'])for r in rows if r['case']==c)for c in meta}
for c in certs:
    c['best_observed']=best[c['case']]
    if 'score_upper'in c:
        c['upper_conflict']=float(c['score_upper'])<c['best_observed']-5e-9
        c['gap_to_best']=float(c['score_upper'])-c['best_observed']
    else:c['upper_conflict']=''
save(BASE/'formal_stage_audit.csv',stages)
save(BASE/'formal_final_certificates.csv',certs)
report=dict(total_runs=len(rows),statuses=dict(Counter(r['status']for r in rows)),max_wall=max(float(r['wall_s'])for r in rows),max_rss=max(int(r['rss_kib'])for r in rows),
    stages_executed=len(stages),stage_killed=sum(r['killed']for r in stages),stage_nonzero=sum(r['returncode']!=0 for r in stages),
    stage_max_rss=max((r['rss_kib']for r in stages),default=0),top_level_certificates=len(certs),cert_upper_conflicts=sum(c['upper_conflict'] is True for c in certs),
    claimed_bound_conflicts=sum(c.get('bound_conflict') is True for c in certs),
    final_claimed_global_both_rounds={s:[c for c in meta if sum(x['case']==c and x['solver']==s and x.get('global_exact') is True and x['solver_status']=='OK' and x['upper_conflict'] is False for x in certs)==2]for s in ('candidate','v13')},
    all_hashes_and_reverse_and_cpu_grid_ok=True,
    memory_note='RLIMIT_AS per process, portfolio child 240MiB and parent 256MiB; observed process max RSS, not aggregate allocation proof.')
(BASE/'formal_audit.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
