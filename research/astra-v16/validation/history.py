import csv,hashlib,json,sys
from pathlib import Path
from decimal import Decimal as D
root=Path(sys.argv[1])
def table(path):
 return list(csv.DictReader(path.open(encoding='utf-8-sig')))
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
old=table(root/'V11/Astra_V11_逐题对照.csv')
bounds=table(root/'V11/Astra_V11_上界复核.csv')
new=table(Path(__file__).parent/'adaptive_bounds.csv')
assert len(old)==len(bounds)==175 and len(new)==25
for row in old:
 assert D(row['V11_均分'])-D(row['V10_均分'])==D(row['净增'])
 for v in ['V10','V11']:
  cols=[v+'_'+k+'轮'for k in ['第一','第二']]
  assert all(row[c+'状态']=='OK' for c in cols)
  assert sum(D(row[c])for c in cols)==2*D(row[v+'_均分'])
for row in bounds:
 for k in ['旧弧指派上界','双指派未定价上界','双指派定价上界','星形单轮上界']:
  assert D(row[k])>=D(row['见证下界'])
for r in new:
 id=r['case'];o=next(v for v in old if v['题号']==id)
 assert sha(root/'s03/inputs'/(id+'.in'))==o['输入SHA256']==r['input_sha']
 assert D(r['upper'])<=D(o['S03已核上界'])+D('0.000000000001')
print('V11',len(old),'rows, 700 OK. Bounds:',len(bounds),'rows. S03 SHA256 25/25')
tot=sum(D(r['candidate'])for r in new)
cap=sum(D(r['upper'])for r in new)
print('V15a historical',tot,'upper',cap,'needed',915-tot)
for kind in sorted(set(r['kind'] for r in new)):
 gap=sum(D(r['upper'])-D(r['candidate'])for r in new if r['kind']==kind)
 print(kind,gap,'minimum needed if all other caps attained',max(0,915-cap+gap))
