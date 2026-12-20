from pathlib import Path
import csv,sys,decimal,json,collections,hashlib
D=decimal.Decimal
w=csv.writer(sys.stdout)
w.writerow(['case','type','v11_archive','blocks','adaptive','diff','bound','gap','status_blocks','status_adaptive','wall_blocks','wall_adaptive','rounds','collected','updates','touched','sha256'])
reference={r['case']:r for r in csv.DictReader(open('certdev.csv'))}
def load(path):
 return {(r['case'],r['solver']):r for r in map(json.loads,open(path))}
samples=[load(p)for p in sys.argv[1:]]
stats=collections.defaultdict(list)
for key,prior in reference.items():
 if not all((key,name) in tab for name in ('blocks','adaptive')for tab in samples): continue
 def records(name):return [tab[key,name]for tab in samples]
 def mean(name):return sum(D(str(q['score']))for q in records(name))/len(samples)
 def field(name,f):return '|'.join(str(q[f])for q in records(name))
 r0,r1=mean('blocks'),mean('adaptive')
 for tab in samples:
    a,b=tab[key,'blocks'],tab[key,'adaptive']
    assert a['sha256']==b['sha256']
    if a['status']=='OK' and float(a['score'])==float(prior['blocks']):
       assert D(str(a['score']))==D(prior['blocks'])
 vals=[dict(x.split('=',1)for x in r.get('log','').split() if '=' in x)for r in records('adaptive')]
 def auxiliary(k):return '|'.join(a.get(k,'')for a in vals)
 w.writerow([key,prior['type'],prior['v11_archive'],r0,r1,r1-r0,prior['root_bound'], D(prior['root_bound'])-r1,
             field('blocks','status'),field('adaptive','status'),field('blocks','wall'),field('adaptive','wall'),
             *map(auxiliary,('rounds','collected','updates','touched')),a['sha256']])
 for g in ('all',prior['type']):stats[g].append((r0,r1))
for g,vec in stats.items():
 v0=sum(x[0]for x in vec);v1=sum(x[1]for x in vec)
 print(g,v0,v1,v1-v0,dict(collections.Counter((b>a)-(b<a)for a,b in vec)),file=sys.stderr)
for tab in samples:print(len(tab),max(r['wall']for r in tab.values()),dict(collections.Counter(r['status']for r in tab.values())),file=sys.stderr)
