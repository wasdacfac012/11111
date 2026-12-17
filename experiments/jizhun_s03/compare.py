"""Compare only matching schedules. Candidate decisions use the sum over all 75 scores."""
import hashlib,json,csv,sys
from decimal import Decimal as D
from pathlib import Path as P
from statistics import mean
from collections import defaultdict
SEEDS=(20261208,4018813,7388503)
def results(base,name):
    p=base/name
    m=json.loads((p/'meta.json').read_text())
    rows={}
    for r in csv.DictReader((p/'results.csv').open()):
        k=(r['case'],int(r['seed']))
        if k in rows or r['valid']!='1' or r['code']!='0' or D(r['seconds'])>5 or int(r['rss_kib'])>262144:
            raise ValueError((name,k,'invalid, duplicate or limit exceeded'))
        rows[k]=D(r['points'])
    return m,rows
def compare(base,ref,run,brief=False):
    a,x=results(base,ref);b,y=results(base,run)
    for k in ('manifest','scorer_src','group','compiler'):
        if a[k]!=b[k]:raise ValueError(k)
    assert set(y)<=set(x)
    keys=sorted(y)
    full=set(keys)=={(f"S03-{i:02d}",s)for i in range(1,26)for s in SEEDS}
    sums=[sum(y[k] for k in keys if k[1]==s)for s in SEEDS]
    diff=[sum(y[k]-x[k] for k in keys if k[1]==s)for s in SEEDS]
    fams=defaultdict(list)
    per=[]
    for case in sorted(set(k[0]for k in keys)):
        old=mean(x[k]for k in keys if k[0]==case)
        new=mean(y[k]for k in keys if k[0]==case)
        ix=int(case[-2:])
        family=next(f for f,ids in dict(open=[1,8,11,14,21,24],flat=[2,7,10,15,19],chains=[3,6,13,17,23],band=[4,9,16,20,25],scarce=[5,12,18,22]).items()if ix in ids)
        fams[family].append(new-old)
        per.append((case,family,old,new,new-old))
    print(run,'vs',ref,'runs',len(keys), 'seeds',*[str(t)for t in sums], 'delta',*[f'{v:+.6f}'for v in diff])
    print('group deltas',' '.join(f'{f}={sum(v):+.6f}' for f,v in fams.items()),'total delta',f'{sum(d for *_,d in per):+.6f}')
    if full:
        status='qualifies' if sum(diff)>D('2.4') else 'below'
        print('mean',f'{sum(sums)/3:.10f}','delta',f'{sum(diff)/3:+.10f}',status)
    else: print('screen only')
    if not brief: print(' '.join(f'{c[-2:]}={d:+.4f}'for c,_,_,_,d in per))
    return per
if __name__=='__main__':
    for run in sys.argv[2:]: compare(P(__file__).resolve().parent/'records',sys.argv[1],run)
