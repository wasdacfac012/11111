"""Rescore stored raw outputs independently from archived hashes. No solver calls."""
from pathlib import Path
import csv, json, subprocess as sp, sys
from decimal import Decimal as D
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from paired import independent,sha
base=Path(__file__).resolve().parents[1]
scratch=Path(sys.argv[1]).resolve()
scorer=Path(sys.argv[2]).resolve()
manifest={name:h for h,name in [r.split() for r in (base/'G/inputs.sha256').read_text().splitlines()]}
def replay(tag):
 root=base/tag
 transfer=tag.startswith('transfer/')
 files=manifest if not transfer else {n:h for h,n in [r.split()for r in (base/'transfer/inputs.sha256').read_text().splitlines()]}
 meta=json.loads((root/'meta.json').read_text())
 rows=list(csv.DictReader((root/'runs.csv').open()))
 cases=list(csv.DictReader((root/'cases.csv').open()))
 names=sorted(meta['names'])
 assert names==[x['case']for x in cases] and len(rows)==4*len(names)
 assert meta['runner']==sha(base/'paired.py')
 summary=json.loads((root/'summary.json').read_text())
 scores={};seen=set();oks=0
 for r in rows:
    name=r['case'];q=int(r['round']);v=r['version'];i=names.index(name)
    key=(name,q,v)
    assert key not in seen and int(r['seed'])==meta['seeds'][q-1] and int(r['cpu'])==meta['cpus'][i%len(meta['cpus'])]
    seen.add(key)
    src=scratch/('s03/inputs' if name.startswith('S03-')else 'gtrial')/(name+'.in')
    if transfer:src=scratch/'transfer'/(name+'.in')
    assert sha(src)==meta['names'][name]
    if '/'in name:assert files[name+'.in']==meta['names'][name]
    stem=root/'runs'/f'{i:03}-{q}-{v}'
    assert json.loads(stem.with_suffix('.json').read_text())['status']==r['status']
    out=stem.with_suffix('.out');assert sha(out)==r['output']
    if r['status']=='OK':
       assert r['exit']=='0' and float(r['wall'])<=meta['limit']and int(r['rss'])<=meta['memory']
       t=sp.check_output([scorer,src,out]).decode()
       assert t==stem.with_suffix('.check').read_text()
       obj=independent(src,out)
       assert D(obj['decimal'])==D(r['decimal']) and abs(D(r['points'])-D(r['decimal']))<=D('5.01e-11')
       assert all(int(obj[k])==int(r[k]) for k in ('cost','gain','risk'))
       oks+=1
    else:assert D(r['points'])==0
    assert D(cases[i][v+str(q)])==D(r['points'])
    scores[key]=r
 for x in cases:
    k=x['case']
    for v in ['baseline','candidate']:
       assert {int(scores[k,i,v]['order']) for i in (1,2)}=={1,2}
       assert D(x[v])==(D(x[v+'1'])+D(x[v+'2']))/2
    for i in (1,2):
       assert scores[k,i,'baseline']['order']!=scores[k,i,'candidate']['order']
    assert D(x['delta'])==D(x['candidate'])-D(x['baseline'])
 for family in sorted(set(x.split('/')[0] for x in names))if tag not in ('S03','HistoryC') else ['S03']:
    subset=[x for x in cases if x['case'].startswith(family)]
    assert len(subset)==25
    for k in ('baseline','candidate','delta','candidate1','candidate2','baseline1','baseline2'):
       assert D(summary[family][k])==sum(D(x[k])for x in subset)
    print(tag,family,summary[family]['baseline'],summary[family]['candidate'],summary[family]['delta'],flush=True)
 print('total',len(rows),'OK',oks,'zeros',len(rows)-oks,flush=True)
for tag in sys.argv[3:]or ['G/results']:replay(tag)
