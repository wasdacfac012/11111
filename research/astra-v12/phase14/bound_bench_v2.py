#!/usr/bin/env python3
"""Development only. Scoring via original independent V12 scorer; offline warm not timed live."""
import csv,pathlib,subprocess,json,time,sys,resource,os
R=pathlib.Path(__file__).resolve().parents[1]
out=R/'phase14/bound_dev_v2';out.mkdir(exist_ok=True)
exe=R/'phase14/bin/bound_pdb_v2';scorer=R/'phase12/bin/scorer'
sys.path.insert(0,str(R/'phase13'));from benchmark import limited_run
def run(p,warm,mode,mu,split,merge):
    key=p.stem+f'.m{mode}.mu{mu}.s{split}.g{merge}.'+('cold' if warm=='-' else 'offline')
    opo=out/(key+'.out');err=out/(key+'.err');met=out/(key+'.time')
    stats=limited_run([str(exe),'3.65',str(warm),str(mode),'search',str(mu),str(split),str(merge)],p,opo,err,4.3,5)
    code=stats['returncode'];wall=stats['wall_s']
    score=0;cost=None;reason=''
    s=subprocess.run([str(scorer),str(p),str(opo)],capture_output=True)
    data=dict(v.split(': ',1) for v in s.stdout.decode().splitlines() if ': ' in v)
    if code==0 and data.get('valid')=='yes':
        score=float(data['points']);cost=int(data['cost'].split()[0]);status='OK'
    else:status='FAIL';reason=data.get('reason','timeout or process failure')
    try:d=json.loads(err.read_text().strip().splitlines()[-1])
    except:d={}
    rss=stats['rss_kib']
    rec=dict(case=p.stem,mode=mode,mu=mu,warm='cold' if warm=='-' else 'offline',status=status,score=score,cost=cost,returncode=code,wall_s=wall,rss_kib=rss,reason=reason)
    rec.update(d)
    print(json.dumps(rec),flush=True)
    return rec

cases=[]
for p in sorted((R/'phase13/chain_resource_dev/inputs').glob('R*.in')):
    cases.append((p,R/'phase13/chain_resource_dev/r1'/f'{p.stem}.full.out'))
for case in ['C13-07','C13-08','C13-12']:
    cases.append((R/'phase13/chain_blind/inputs'/f'{case}.in',R/'phase13/chain_formal_mixed/r1'/f'{case}.baseline.out'))
if len(sys.argv)>1:cases=[(p,w) for p,w in cases if any(p.stem.startswith(z) for z in sys.argv[1:])]
rows=[]
for p,w in cases:
    for warm,mode,mu,split,merge in [('-',2,1000,0,1),('-',2,1000,1,0),('-',2,1000,1,1),(w,2,1000,1,1)]:
        rows.append(run(p,warm,mode,mu,split,merge))
cols=list(dict.fromkeys(x for r in rows for x in r))
with (out/'runs.csv').open('w') as f:
    wr=csv.DictWriter(f,fieldnames=cols);wr.writeheader();wr.writerows(rows)
