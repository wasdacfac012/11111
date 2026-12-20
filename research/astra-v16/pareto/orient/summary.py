from pathlib import Path
from decimal import Decimal as D
import sys,json,csv,collections
def load(p):
 out={}
 for r in map(json.loads,open(p),):
    z=dict(x.split('=',1)for x in r.get('log','').split() if '=' in x)
    out.setdefault(r['case'],{})[r['mode']]=(r,z)
 return out
name=sys.argv[1]
tabs=[load(name+'_'+batch+'.jsonl')for batch in ('first','reverse')]
cases=sorted(tabs[0])
w=csv.writer(sys.stdout)
w.writerow(['case','plain1','cut1','plain2','cut2','mean_plain','mean_cut','diff','min_bill_proven','budget','root_plain_x2','root_cut_x2','initial_plain','initial_cut','plain_proofs','cut_proofs','plain_nodes1','cut_nodes1','plain_nodes2','cut_nodes2','status','wall','sha256'])
sums=[D(0)]*4
for c in cases:
 if any(c not in tab or len(tab[c])!=2 for tab in tabs):continue
 runs=[t[c][m]for t in tabs for m in (0,1)]
 hashes={r['sha256']for r,z in runs}
 assert len(hashes)==1
 score=[D(str(r['score']))for r,z in runs];a,b,x,y=score
 sums=[a+b for a,b in zip(sums,score)]
 opt={z['best']for r,z in runs if z.get('proof')=='1'}
 assert len(opt)<=1
 if opt:
    for r,z in runs:
       if r['status']=='OK':assert r['bill']>=int(next(iter(opt)))
 z=[item[1]for item in runs]
 w.writerow([c,*score,(a+x)/2,(b+y)/2,(b+y-a-x)/2,next(iter(opt),''),z[0].get('budget',z[1].get('budget','')),*[q.get(k,'')for k in ('lb2','construct')for q in z[:2]],*[sum(el.get('proof')=='1'for el in z[i::2])for i in (0,1)],*[q.get('nodes','')for q in z],'|'.join(r['status']for r,q in runs),'|'.join(str(round(r['wall'],6))for r,q in runs),next(iter(hashes))])
print(sums,file=sys.stderr)
for table in tabs:
 for m in (0,1):
    g=[t[m]for t in table.values()if m in t]
    if g:print(m,collections.Counter(r['status']for r,z in g),sum(z.get('proof')=='1'for r,z in g),sum(int(z.get('nodes','0'))for r,z in g),round(max(r['wall']for r,z in g),4),round(sum(r['wall']for r,z in g),4),file=sys.stderr)
