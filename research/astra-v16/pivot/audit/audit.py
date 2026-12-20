"""Read only the frozen V16e source and 19 previously revealed development cases."""
from pathlib import Path
from decimal import Decimal, getcontext
from collections import Counter
import csv,sys,os,subprocess,tempfile,hashlib,json,re
assert __debug__,'run without -O'
getcontext().prec=48
here=Path(__file__).resolve().parent
root=here.parents[1]/'v16e'
dev=Path(sys.argv[1]) if len(sys.argv)>1 else root.parents[1]/'scratch/v16e'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def manifest(p):return {s.split()[1]:s.split()[0]for s in p.read_text().splitlines()if s.strip()}
locks=manifest(root/'development.sha256')
for f,hash0 in locks.items():assert digest(root/f)==hash0
with tempfile.TemporaryDirectory() as d:
    build=Path(d)/'check.cpp'
    subprocess.run([sys.executable,'-B',root/'build.py',build],check=True)
    assert digest(build)==locks['Astra_V16e.cpp']
print('source_sha256',locks['Astra_V16e.cpp'],'manifest_entries',len(locks),'rebuild_byte_equal',True)
reg=root/'regression'
conf=json.loads((reg/'meta.json').read_text())
binary=dev/'exact'
if binary.exists():
    assert digest(binary)==manifest(root/'binaries.sha256')['exact']==conf['exes']['candidate']
    print('binary_sha256',digest(binary))
    print('ELF_libraries',re.findall(r'\[([^]]+)\]',subprocess.check_output(['readelf','-d',binary],text=True)))
    names=subprocess.check_output(['nm','-D','--undefined-only',binary],text=True)
    print('selected_imports',re.findall(r'\b(fread|fopen|openat|execve|fork|popen|pthread_create|getenv|socket|connect|getrusage|malloc_trim)@',names))
elif not binary.exists():print('binary_absent')
cases=manifest(root/'inputs.sha256')
assert len(cases)==len(conf['names'])==19 and conf['cpus']==[0]
runs=list(csv.DictReader((reg/'runs.csv').open()))
assert len(runs)==76
seen=set();rows=[];modes=Counter()
def milli(v):
    x=Decimal(v.decode())*1000
    assert int(x)==x
    return int(x)
for f,hash0 in cases.items():
    name=f[:-3];p=dev/'inputs'/f
    assert hash0==digest(p)==conf['names'][name]
    a=p.read_bytes().splitlines();n,initial,cap=map(int,a[0].split())
    jobs=[j.split() for j in a[1:n+1]]
    g=[j.split() for j in a[n+1:2*n+1]]; r=[j.split()for j in a[2*n+1:3*n+1]]
    count=int(a[3*n+1])
    assert len(a)==4*n+2+count
    prec=[tuple(map(int,v.split()))for v in a[3*n+2:3*n+2+count]]
    window=[tuple(map(int,v.split()))for v in a[-n:]]
    group=[row for row in runs if row['case']==name]
    assert len(group)==4
    for row in group:
       k,round_id=row['version'],int(row['round'])
       key=(name,k,round_id);assert key not in seen;seen.add(key)
       assert row['status']=='OK' and row['cpu']=='0'and row['exit']=='0' and int(row['seed'])==conf['seeds'][round_id-1]
       assert float(row['wall'])<=4.30 and int(row['rss'])<=262144
       stem=reg/'runs'/('%03d-%d-%s'%(sorted(conf['names']).index(name),round_id,k))
       log=json.loads(stem.with_suffix('.json').read_text())
       assert all(str(log[q])==row[q] for q in row)
       out=stem.with_suffix('.out')
       assert digest(out)==row['output']
       order=[int(x)-1 for x in out.read_text().split()]
       assert sorted(order)==list(range(n))
       pos={x:t+1 for t,x in enumerate(order)}
       assert all(pos[x-1]<pos[y-1]for x,y in prec)
       assert all(lo<=pos[i]<=hi for i,(lo,hi)in enumerate(window))
       cost=quality=rest=0
       for x in reversed(order):
          q,o,fee,out_fee=jobs[x];quality+=milli(q)
          cost+=int(o)*(rest+int(out_fee))
          rest+=int(fee)
       cost+=initial*rest
       gain,risk=[sum(milli(w[x][y])for x,y in zip(order,order[1:]))for w in (g,r)]
       assert cost<=cap and (cost,gain,risk)==tuple(int(row[u])for u in ('cost','gain','risk'))
       den=quality+100000*(n-1)
       points=(Decimal(100)*(quality+gain)/den if den else Decimal(100))*(-Decimal(cost)/cap-Decimal(risk)/500000).exp()
       diff=abs(points-Decimal(row['points']))
       assert diff<Decimal('5.01e-11')
       if k=='candidate':
          logtext=stem.with_suffix('.err').read_text()
          mode=re.findall(r'"mode":"(.*?)"',logtext)[-1]
          branch=re.findall(r'fused branch=(\w+)',logtext)[-1]
          modes[branch+' / '+mode]+=1
       else:mode=branch='-'
       rows.append([name,k,round_id,n,branch,mode,cost,gain,risk,row['points'],str(diff),row['wall'],row['rss']])
    for side in ('baseline','candidate'):
       assert sorted(x['order'] for x in group if x['version']==side)==['1','2']
    for rd in ('1','2'):
       assert sorted(x['order'] for x in group if x['round']==rd)==['1','2']
with (here/'replay.csv').open('w',newline='')as out:
    w=csv.writer(out);w.writerow('case version round n classified mode cost gain risk points absolute_error wall rss_KiB'.split());w.writerows(rows)
for side in ('baseline','candidate'):
    values=[r for r in rows if r[1]==side]
    print(side,'n',len(values),'wall_max',max(float(r[-2])for r in values),'rss_KiB_max',max(int(r[-1])for r in values),'abs_error_max',max(Decimal(r[-3])for r in values))
print('candidate_modes',dict(modes),'all_orders_reversed',True)
