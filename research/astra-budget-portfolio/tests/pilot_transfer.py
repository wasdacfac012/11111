import argparse,csv,concurrent.futures as cf,subprocess as sp,pathlib,re,os
p=argparse.ArgumentParser();p.add_argument('out',type=pathlib.Path);p.add_argument('input',type=pathlib.Path);p.add_argument('warm',type=pathlib.Path);p.add_argument('--round',type=int,default=1);a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=False)
cpu=sorted(os.sched_getaffinity(0));seeds=[None,15076213,21845899]
def score(i,o):
 x=sp.run(['../frozen/bin/scorer',i,o],capture_output=True,text=True)
 m=re.search(r'^points: (.+)$',x.stdout,re.M)
 return float(m.group(1)) if m and not x.returncode else 0.
def work(arg):
 j,w=arg;c=w.name.split('_')[1];i=a.input/(c+'.in');out=a.out/(c+'.out')
 b=score(i,w)
 rr=sp.run(['taskset','-c',str(cpu[j%len(cpu)]),'bin/transfer',w,'.53',str(seeds[a.round])],stdin=i.open(),capture_output=True,text=True,timeout=2)
 out.write_text(rr.stdout);v=score(i,out)
 r=dict(case=c,status='OK' if not rr.returncode and v>0 else 'ERROR',anchor=b,score=v,gain=v-b)
 r.update(dict(t.split('=',1)for t in rr.stderr.strip().split() if '=' in t))
 return r
with cf.ThreadPoolExecutor(max_workers=len(cpu))as e:rs=list(e.map(work,enumerate(sorted(a.warm.glob(f'R{a.round}_*_candidate.warm')))))
with (a.out/'runs.csv').open('w',newline='')as f:
 w=csv.DictWriter(f,list(dict.fromkeys(k for r in rs for k in r)));w.writeheader();w.writerows(rs)
print(len(rs),sum(r['status']=='OK'for r in rs),sum(r['gain']for r in rs),[(r['case'],r['gain']) for r in rs if abs(r['gain'])>1e-9])
