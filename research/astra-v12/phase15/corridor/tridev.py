from dev import *
def go(folder,steps='400'):
 outdir=P/folder;outdir.mkdir(exist_ok=False)
 src=[]
 for i in sorted(Path('phase15/s03').glob('S03-*.in')):
  src.append(('s03',i,Path('phase15/bench/dev/r1')/(i.stem+'.fused.out')))
 for i in sorted(Path('phase12/dev/inputs').glob('*.in')):
  src.append(('dev',i,Path('phase12/dev_baseline/r1')/(i.stem+'.baseline.out')))
 prior={r['case']:r['upper']for r in csv.DictReader(open('phase15/bench/dev/runs.csv'))}
 results=[]
 for group,ins,w in src:
  prob=read_problem(ins); b=check(prob,w);o=outdir/(ins.stem+'.out'); e=outdir/(ins.stem+'.err');diag=outdir/(ins.stem+'.diag')
  r=limited_run([P/'tri',w,steps,'3.90',diag],ins,o,e,4.30,3)
  if r['returncode']==3:r['status']='UNSUPPORTED'
  if r['status']=='OK':
   rec=json.loads(e.read_text().splitlines()[-1])
   assert Decimal(str(rec['triple_upper']))>=b[0]
  else:rec={}
  t=dict(group=group,case=ins.stem,n=prob[0],instance=ins,instance_sha=sha(ins),warm=w,warm_sha=sha(w),before_pts=b[0],prior=prior.get(ins.stem,''),**{k:v for k,v in r.items()if k!='score'})
  t.update(rec)
  results.append(t);print(ins.stem,r['status'],rec.get('pair_upper'),rec.get('triple_upper'),t['prior'],flush=True)
  with (outdir/'results.csv').open('w',newline='')as f:
   c=csv.DictWriter(f,list(dict.fromkeys(k for a in results for k in a)));c.writeheader();c.writerows(results)
 print('n',len(results),'ok',sum(x['status']=='OK'for x in results),'improved',sum(x.get('greedy',0)>0 for x in results),'peak',max(x['rss_kib']for x in results),'maxwall',max(x['wall_s']for x in results))
if __name__=='__main__':go(*sys.argv[1:])
