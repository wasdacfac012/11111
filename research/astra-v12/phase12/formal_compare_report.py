#!/usr/bin/env python3
"""Postprocess two completed paired blind tests without algorithm changes."""
import csv,json,statistics,hashlib,re
from collections import Counter,defaultdict
from pathlib import Path
P=Path(__file__).resolve().parent
result={}
allr={}
for lab in 'AB':
 root=P/f'formal_{lab}'
 runs=list(csv.DictReader((root/'runs.csv').open()))
 assert len(runs)==148
 ordered=defaultdict(dict)
 for r in runs:
    ordered[r['case'],r['solver']][r['round']]=r
    if r['status']=='OK':
       path=root/f"r{r['round']}"/f"{r['case']}.{r['solver']}.out"
       assert hashlib.sha256(path.read_bytes()).hexdigest()==r['out_sha256']
 for k,v in ordered.items():
    assert set(v)=={'1','2'} and int(v['1']['run_order'])+int(v['2']['run_order'])==3
    assert v['1']['seed']=='15076213'and v['2']['seed']=='21845899'
 print(lab,'verified 148 runs, order reversed for all 74 case/solver pairs, all legal output hashes')
 allr[lab]=runs
 comp=list(csv.DictReader((root/'comparison.csv').open()))
 result[lab]={}
 for role in ('blind-ordinary','blind-stress','ALL'):
    sub=[r for r in comp if role=='ALL'or r['role']==role]
    m=len(sub)
    stats={'cases':m}
    for s in ('baseline','candidate'):
       for rd in ('1','2'):
          stats[f'{s}_r{rd}']=sum(float(r[f'{s}_r{rd}_score'])for r in sub)
       stats[f'{s}_mean']=sum(float(r[f'{s}_mean'])for r in sub)
    stats['delta']=stats['candidate_mean']-stats['baseline_mean']
    stats['delta_r1']=stats['candidate_r1']-stats['baseline_r1']
    stats['delta_r2']=stats['candidate_r2']-stats['baseline_r2']
    delta=[float(r['delta'])for r in sub]
    stats.update(win=sum(v>1e-8 for v in delta),tie=sum(abs(v)<=1e-8 for v in delta),loss=sum(v< -1e-8 for v in delta))
    result[lab][role]=stats
 result[lab]['branches']={}
 for branch in sorted({r['baseline_r1_program']for r in comp}):
    sub=[r for r in comp if r['baseline_r1_program']==branch]
    result[lab]['branches'][branch]={'cases':len(sub),'total_delta':sum(float(r['delta'])for r in sub),
                         'wins':sum(float(r['delta'])>1e-8 for r in sub),'losses':sum(float(r['delta'])< -1e-8 for r in sub)}
if 'B' in allr:
 proofs=[]
 for r in allr['B']:
    if r['solver']!='candidate':continue
    log=(P/'formal_B'/f"r{r['round']}"/f"{r['case']}.candidate.err").read_text(errors='replace')
    p=re.search(r'"proof":"([^"]+)"',log)
    if p:
       row=dict(case=r['case'],round=r['round'],score=r['score'],proof=p[1],status=r['status'])
       for name in ('global_upper','raw_upper','raw_scale','normalizer'):
          a=re.search(r'"'+name+r'":"?([\d.eE+-]+)',log)
          if a:row[name]=a[1]
       proofs.append(row)
 cols=list(dict.fromkeys(k for r in proofs for k in r))
 with (P/'formal_B_small_proofs.csv').open('w',newline='')as f:
    w=csv.DictWriter(f,cols);w.writeheader();w.writerows(proofs)
 result['B']['small_proofs']=dict(Counter(r['proof']for r in proofs))
 result['B']['child_status']={
   k:dict(Counter((r.get(k+'_ret',''),r.get(k+'_killed',''))for r in allr['B']if r['solver']=='candidate'and r.get(k+'_ret','')))
   for k in ('first','second')
 }
 # Convert tuple keys to human-readable strings.
 result['B']['child_status']={k:{f'ret{a}_killed{b}':v for (a,b),v in c.items()}for k,c in result['B']['child_status'].items()}
result['baseline_retest_noise']={}
for role in ('blind-ordinary','blind-stress','ALL'):
 result['baseline_retest_noise'][role]=result['B'][role]['baseline_mean']-result['A'][role]['baseline_mean']
(P/'formal_report.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,ensure_ascii=False,indent=2))
