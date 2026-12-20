import sys,subprocess as sb,re,itertools as it
from pathlib import Path
sys.path.insert(0,'phase12')
from small_exact import mk,encode
import benchmark as b
root=Path('phase15/exchange');name=sys.argv[1];e=root/name
rows=[];tmp=root/'flex_sample.out'
for seed in range(1050302,1050428):
 p,w=mk(seed);tmp.write_text(' '.join(str(k+1) for k in w))
 r=sb.run([str(e),str(tmp),'test'],input=encode(p),capture_output=True)
 assert r.returncode==0,(seed,r.stderr)
 x=dict(re.findall(r'(\w+)=([\d.-]+)',r.stderr.decode()))
 rows.append(dict(seed=seed,n=p.n,**x))
b.save_csv(root/(name+'_small.csv'),rows)
print('passed',len(rows),sum(int(x['verified']) for x in rows),sum(int(x['positive']) for x in rows));tmp.unlink()
