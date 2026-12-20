from decimal import Decimal as D
import csv,sys,json
def load(path):
 return {(r['case'],r['mode']):r for r in (json.loads(x,parse_float=D)for x in open(path))}
a,b=map(load,('condition_first.jsonl','condition_reverse.jsonl'))
w=csv.writer(sys.stdout)
w.writerow(['case','n','chains','base','single','joint','single_gain','joint_gain','wall_base','wall_single','wall_joint','failures','same_routes'])
s=[D(0)]*5
for i in (1,6,15,20,25,54,72):
 name=f'V{i:03}';modes=(2,3,4)
 runs=[t[name,m]for t in (a,b)for m in modes]
 assert len({x['sha256']for x in runs})==1
 x,y,z=[(D(a[name,m]['score'])+D(b[name,m]['score']))/2 for m in modes]
 row=[x,y,z,y-x,z-x];s=[u+v for u,v in zip(s,row)]
 log=dict(x.split('=',1)for x in a[name,4].get('log','').split() if '=' in x)
 w.writerow([name,log.get('directed',''),log.get('chains',''),*row,*[max(a[name,m]['wall'],b[name,m]['wall'])for m in modes],sum(r['status']!='OK'for r in runs),all(a[name,m].get('order','')==b[name,m].get('order')for m in modes)])
w.writerow(['total','','',*s])
