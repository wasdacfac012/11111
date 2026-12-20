from pathlib import Path
import csv,subprocess,time,resource
root=Path(__file__).resolve().parent
def run(p,w,stop):
    if not w.exists():return [p.stem,'missing','','','','','','','','','','','']
    with p.open('rb') as f:
        ps=subprocess.run(['taskset','-c','8',str(root/'bin/rank_cut_tight'),str(w),str(stop),'20'],stdin=f,capture_output=True,text=True,timeout=stop+2,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,256*1024**2)))
    v=ps.stdout.strip().split(',')
    return [p.stem,'OK' if ps.returncode==0 else f'FAIL{ps.returncode}',*(v if len(v)==11 else ['']*11),ps.stderr.strip()]
header='case status n witness root cut start_violation last_violation cuts ap_evals sec first_derivative stationary message'.split()
with open('rank_cut_tight_small.csv','w') as f:
    wr=csv.writer(f);wr.writerow(header)
    for p in sorted((root/'small_exact/inputs').glob('*.in')):
        w=root/'small_exact/optima'/f'{p.stem}.out'
        r=run(p,w,0.5);wr.writerow(r);f.flush()
print('small done',flush=True)
with open('rank_cut_tight_dev.csv','w') as f:
    wr=csv.writer(f);wr.writerow(header)
    for p in sorted((root/'dev/inputs').glob('*.in')):
        w=root/'dev_baseline/r1'/f'{p.stem}.baseline.out'
        try:r=run(p,w,3.85)
        except subprocess.TimeoutExpired:r=[p.stem,'TIMEOUT',*['']*10]
        wr.writerow(r);f.flush()
        print(*r[:13],flush=True)
