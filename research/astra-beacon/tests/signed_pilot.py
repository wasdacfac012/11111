import argparse,csv,pathlib,os,concurrent.futures as cf,subprocess as sp,re
p=argparse.ArgumentParser()
p.add_argument('inputs',type=pathlib.Path);p.add_argument('anchors',type=pathlib.Path);p.add_argument('dest',type=pathlib.Path)
p.add_argument('--round',type=int,default=1);p.add_argument('--audit',action='store_true')
a=p.parse_args();a.dest.mkdir(parents=True,exist_ok=False);cp=sorted(os.sched_getaffinity(0))
def sc(i,o):
  x=sp.run(['bin/scorer',i,o],capture_output=True,text=True,check=True);return float(re.search(r'points: ([0-9.]+)',x.stdout).group(1))
def run(z):
 j,w=z;k=w.name.split('_')[1];i=a.inputs/(k+'.in');out=[]
 modes=['guided','random'] if not a.audit else ['guided']
 if j%2:modes.reverse()
 b=sc(i,w)
 for mode in modes:
  v=a.dest/f'{k}_{mode}.out';t=sp.run(['taskset','-c',str(cp[j%len(cp)]),'bin/signed',w,'.43',str([0,15076213,21845899][a.round]),mode,str(int(a.audit))],stdin=i.open(),capture_output=True,text=True,check=True,timeout=2)
  v.write_text(t.stdout);s=sc(i,v)
  x=dict(case=k,mode=mode,anchor=b,score=s,delta=s-b);x.update(dict(t.split('=',1)for t in t.stderr.strip().split()if '=' in t));out.append(x)
 return out
W=sorted(a.anchors.glob(f'R{a.round}_*_candidate.warm'))
with cf.ThreadPoolExecutor(max_workers=len(cp))as e:
 rows=[v for a0 in e.map(run,enumerate(W)) for v in a0]
with (a.dest/'runs.csv').open('w',newline='')as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
for k in sorted({v['mode']for v in rows}):
 a0=[r for r in rows if r['mode']==k];print(k,len(a0),sum(r['delta']for r in a0),sum(int(r['independent_checks'])for r in a0),
 [(v['case'],v['delta'],v['max_span'])for v in a0 if v['delta']>1e-9])
