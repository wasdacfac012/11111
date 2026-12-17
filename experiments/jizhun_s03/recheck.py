"""Independent validation of benchmark outputs using integer input scaling and decimal exp."""
from decimal import Decimal as D, getcontext
from pathlib import Path as P
from collections import defaultdict
import hashlib,json,csv,sys
getcontext().prec=40
root=P(__file__).resolve().parent
def milli(s):
    x=D(s.decode())*1000
    assert x==int(x)
    return int(x)
def validate(data,o):
    t=data.split()
    n,L,B=map(int,t[:3]); k=3
    q=0;tasks=[]
    for i in range(n):
        q+=milli(t[k]); tasks.append(tuple(map(int,t[k+1:k+4])));k+=4
    a=k; b=a+n*n;k=b+n*n
    assert all(z.isdigit() for z in o.split())
    order=[int(z)-1 for z in o.split()]
    assert sorted(order)==list(range(n))
    pos={u:i+1 for i,u in enumerate(order)}
    count=int(t[k]);k+=1
    for _ in range(count):
        u,v=map(int,t[k:k+2]);k+=2
        assert pos[u-1]<pos[v-1]
    for u in range(n):
        lo,hi=map(int,t[k:k+2]);k+=2
        assert lo<=pos[u]<=hi
    assert k==len(t)
    # Count the input price for each output by traversing the route backwards.
    pin=cost=0
    for u in reversed(order):
        length,inp,out=tasks[u]
        cost+=length*(out+pin);pin+=inp
    cost+=L*pin
    assert 0<=cost<=B
    idx=[i*n+j for i,j in zip(order,order[1:])]
    gain=sum(milli(t[a+p])for p in idx)
    risk=sum(milli(t[b+p])for p in idx)
    top=q+100000*(n-1)
    quality=D(q+gain)/top if top else D(1)
    points=100*quality*(-D(cost)/B-D(risk)/500000).exp()
    return points,cost,gain,risk
def check(tag):
    folder=root/'records'/tag
    meta=json.loads((folder/'meta.json').read_bytes())
    g=meta['group']
    manifest=root/('inputs.sha256' if g in ['S01','S02']else f'{g}.sha256')
    assert hashlib.sha256(manifest.read_bytes()).hexdigest()==meta['manifest']
    hashes={s:h for h,s in map(str.split,manifest.read_text().splitlines())}
    inputs={}
    keys=set()
    seed_totals=defaultdict(D);totals=defaultdict(D)
    with (folder/'results.csv').open() as f:
        for r in csv.DictReader(f):
            case=r['case'];seed=int(r['seed'])
            if case not in inputs:
                inputs[case]=(root/'inputs'/(case+'.in')).read_bytes()
                assert hashlib.sha256(inputs[case]).hexdigest()==hashes[case+'.in']
            assert (case,seed) not in keys
            keys.add((case,seed))
            o=(folder/(case+'_'+str(seed)+'.out')).read_bytes()
            assert hashlib.sha256(o).hexdigest()==r['sha256']
            assert int(r['valid']) and int(r['code'])==0 and D(r['seconds'])<=5 and int(r['rss_kib'])<=262144
            p,c,gain,risk=validate(inputs[case],o)
            assert c==int(r['cost']) and gain==D(r['gain'])*1000 and risk==D(r['risk'])*1000
            assert abs(p-D(r['points']))<=D('0.00000000005001'),(case,seed,p,r['points'])
            seed_totals[seed]+=p;totals[seed]+=D(r['points'])
    assert keys=={(f'{g}-{i:02d}',s)for i in meta['cases']for s in meta['seeds']}
    assert [totals[s]for s in meta['seeds']]==list(map(D,json.loads((folder/'summary.json').read_bytes())['totals']))
    print(tag,'verified',len(keys),'original scorer %.11f'%(sum(totals.values())/len(totals)),'independent %.11f'%(sum(seed_totals.values())/len(totals)))
if __name__=='__main__':
    for tag in sys.argv[1:]:check(tag)
