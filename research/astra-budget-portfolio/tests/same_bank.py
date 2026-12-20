import argparse,concurrent.futures as cf,csv,re,subprocess as sp,os
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('exe',type=Path);p.add_argument('formal',type=Path);p.add_argument('inputs',type=Path);p.add_argument('out',type=Path)
a=p.parse_args();cpu=sorted(os.sched_getaffinity(0))
seeds={1:15076213,2:21845899}
W=sorted(a.formal.glob('R*_candidate.warm'))
def run(z):
 j,path=z
 rr,k,_=path.stem.split('_');seed=seeds[int(rr[1:])]
 with (a.inputs/(k+'.in')).open('rb')as f:
   q=sp.run(['taskset','-c',str(cpu[j%len(cpu)]),a.exe.resolve(),path,'2.5',str(seed),'1','audit','conflict','14'],stdin=f,capture_output=True,timeout=4)
 lines=q.stderr.decode().splitlines()
 row=dict(round=rr,case=k,returncode=q.returncode)
 for l in lines:
    if l.startswith(('audit_same_bank','trials=')):
       row.update(dict(t.split('=',1)for t in l.split()if '='in t))
 return row
with cf.ThreadPoolExecutor(max_workers=len(cpu))as e:R=list(e.map(run,enumerate(W)))
with a.out.open('w',newline='')as f:
 w=csv.DictWriter(f,list(dict.fromkeys(k for row in R for k in row)));w.writeheader();w.writerows(R)
b=[x for x in R if x.get('audit_complete')=='1']
print(len(R),'anchors;',len(b),'complete; pair>one',sum(float(x['pair'])>float(x['one'])+1e-9 for x in b),
 'pair>nodebt',sum(float(x['pair'])>float(x['nodebt'])+1e-9 for x in b),
 'sum extra pair vs single',sum(float(x['pair'])-float(x['one']) for x in b))
