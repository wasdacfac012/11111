from pathlib import Path
import csv, json,sys
from decimal import Decimal as D
from collections import Counter
folder=Path(__file__).resolve().parent
def csvlist(p):
 with p.open()as f:return list(csv.DictReader(f))
def write(name,items):
 with (folder/name).open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
fields='baseline1 baseline2 baseline candidate1 candidate2 candidate delta upper gap'.split()
profiles={x['case']:x for x in csvlist(folder/'manifest.csv')}
out=[];totals=[];status=Counter()
for run in ['first','next']:
 p=folder/run
 if not (p/'gaps.csv').exists():continue
 results=csvlist(p/'gaps.csv')
 meta=json.loads((p/'meta.json').read_text())
 assert meta['seeds']==[15076213,21845899] and meta['cpus']==([1]if run=='first'else [0,1])
 assert meta['limit']==4.3 and meta['memory']==262144
 if run=='first':exes=meta['exes']
 assert exes==meta['exes']
 for r in results:
  g,code=r['case'].split('/')
  z=profiles[code];assert z['sha256']==meta['names'][r['case']]
  assert D(r['candidate'])-D(r['baseline'])==D(r['delta'])
  assert D(r['upper'])-D(r['candidate'])==D(r['gap'])
  out.append(dict(type=z['type'],n=z['n'],reward=z['reward'],**r))
 status.update(json.loads((p/'summary.json').read_text())['status'])
def summarize(tag,subset,d):
 assert len(subset)==25*d
 return dict(group=tag,n=len(subset),**{i:sum(D(x[i])for x in subset)/d for i in fields},win=sum(D(x['delta'])>0 for x in subset),tie=sum(D(x['delta'])==0 for x in subset),loss=sum(D(x['delta'])<0 for x in subset))
for tag in sorted(set(x['case'].split('/')[0] for x in out)):
 totals.append(summarize(tag,[x for x in out if x['case'].startswith(tag+'/')],1))
if len(out)==75:totals.append(summarize('transfer per 25',out,3))
write('cases.csv',out);write('summary.csv',totals);print(status);print((folder/'summary.csv').read_text())
