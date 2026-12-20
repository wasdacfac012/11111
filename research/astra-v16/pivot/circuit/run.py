import csv,subprocess as sp,zipfile,resource,tempfile,hashlib,sys
from pathlib import Path
root=Path('../../../scratch').resolve()
meta={r['case']:r for r in csv.DictReader((root/'I/manifest.csv').open())}
ref=Path('../../dual/orbit/orbit.zip')
def limit():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
with tempfile.TemporaryDirectory() as td,zipfile.ZipFile(ref) as pool,open('pairs.csv','w') as p,open('cases.csv','w') as allout,zipfile.ZipFile('winners.zip','w',compression=zipfile.ZIP_DEFLATED) as archive:
 p.write('case,rank1,rank2,changed_arcs,nontrivial_cycles,largest_cycle,hybrids,one_cycle,precedence,position,budget,beat_pair,beat_pool,tangent_positive,first,second,hybrid_best_or_minus1\n')
 allout.write('case,group,n,parents,pairs,max_cycles,hybrids,one_cycle,precedence,position,budget,beat_pair,beat_pool,tangent_positive,pool_best,new_best,delta,log_bound,score_bound\n')
 for name in sorted(pool.namelist()):
  if not name.endswith('.parents'):continue
  k='V'+name[5:8];m=meta[k]
  f=root/'I/inputs'/(k+'.in')
  assert hashlib.sha256(f.read_bytes()).hexdigest()==m['sha256']
  parent=Path(td)/'parents';parent.write_bytes(pool.read(name))
  r=sp.run([sys.argv[1],parent],input=f.read_bytes(),capture_output=True,preexec_fn=limit,check=True)
  for line in r.stderr.decode().splitlines():p.write(k+','+line+'\n')
  report,sol=r.stdout.decode().splitlines()
  out=Path(td)/(k+'.out');out.write_text(sol+'\n')
  score=sp.check_output([root/'Astra_research/reproduce/local_scorer',f,out],text=True)
  assert score.startswith('valid: yes') and abs(float(report.split(',')[12])-float(score.split()[-1]))<1e-8
  archive.write(out,out.name);archive.writestr(k+'.verdict',score)
  allout.write(','.join([k,m['type'],m['n'],report])+'\n');allout.flush()
