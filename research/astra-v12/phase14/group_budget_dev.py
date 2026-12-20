#!/usr/bin/env python3
"""Old development only; same-root comparison, pinned single CPU externally."""
import csv,subprocess,resource,time,tempfile,sys,pathlib,hashlib,json
P=pathlib.Path(__file__).resolve().parent; dev=P.parent/'phase12/dev'; out=P/'group_budget_dev';out.mkdir(exist_ok=True)
meta={x['case']:x for x in csv.DictReader((dev/'manifest.csv').open())}
keys=['case','type','n','m','smith_ratio','witness_ratio','mu','status','root_sec','diag_sec','root_ub','witness_score','cutoff','total_ep','finite_ep','old_ep','new_ep','new_ep_budget_infeas','new_ep_credit','ep_stronger','ep_new_inf','old_t','new_t','t_stronger','max_credit','max_t_delta','budget_impossible','positive_credit','root_sha','new_sha','reason']
want=sys.argv[1:] or sorted(meta)
def parse(s):
 a=s.split();return dict(zip(a[::2],a[1::2]))
def limit():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
rows=[]
for name in want:
 m=meta[name];r={k:''for k in keys};r.update(case=name,type=m['type'],n=m['n'],m=m['m'],smith_ratio=int(m['smith_cost'])/int(m['budget']),witness_ratio=int(m['witness_cost'])/int(m['budget']))
 try:
  with tempfile.TemporaryDirectory() as td:
   before=pathlib.Path(td)/'before.bin';after=pathlib.Path(td)/'after.bin';t=time.monotonic()
   z=subprocess.run([P/'bin/group_last_budget_root',dev/'witnesses'/f'{name}.out',after,before],input=(dev/'inputs'/f'{name}.in').read_bytes(),capture_output=True,timeout=15,preexec_fn=limit)
   r['root_sec']=time.monotonic()-t;(out/f'{name}.root.log').write_bytes(z.stdout+z.stderr)
   if z.returncode:raise RuntimeError(f'root_returncode_{z.returncode}')
   a=parse(z.stdout.decode());r.update({k:a[k] for k in ['mu','root_ub','witness_score','cutoff','budget_impossible','positive_credit']});r['root_sha']=hashlib.sha256(before.read_bytes()).hexdigest();r['new_sha']=hashlib.sha256(after.read_bytes()).hexdigest()
   t=time.monotonic();y=subprocess.run([P/'bin/group_last_budget_diag',before,after],capture_output=True,timeout=10,preexec_fn=limit);r['diag_sec']=time.monotonic()-t;(out/f'{name}.diag.log').write_bytes(y.stderr)
   if y.returncode:raise RuntimeError(f'diag_returncode_{y.returncode}')
   (out/f'{name}.csv').write_bytes(y.stdout);b=parse(y.stderr.decode());r.update({k:b[k]for k in ['total_ep','finite_ep','old_ep','new_ep','new_ep_budget_infeas','new_ep_credit','ep_stronger','ep_new_inf','old_t','new_t','t_stronger','max_credit','max_t_delta']});r['status']='ok'
 except Exception as e:r['status']='fail';r['reason']=str(e)
 rows.append(r)
 print(name,r['status'],'mu',r['mu'],'t',r['old_t'],'->',r['new_t'],'ep',r['old_ep'],'->',r['new_ep'],'credit',r['new_ep_credit'],'budget',r['new_ep_budget_infeas'],r['reason'],flush=True)
 with (P/'group_budget_development.csv').open('w')as f:w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)
