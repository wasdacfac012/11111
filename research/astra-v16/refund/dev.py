import subprocess as sp,sys,csv,json
from pathlib import Path
root=Path(sys.argv[1]).resolve()
exe=Path(sys.argv[2]).resolve();out=Path(sys.argv[3])
out.mkdir(exist_ok=True)
with open(out/'dev.csv','w')as f:
 w=csv.writer(f);w.writerow('id type n status points warm delta nodes depth leaves first last optimistic wall bill_min'.split())
 for r in list(csv.DictReader((root/'I/manifest.csv').open()))[:int(sys.argv[4])]:
    k=r['case'][1:];inp=root/f'I/inputs/V{k}.in';b=root/f'warm/{k}.log'
    warm=float(json.loads(b.read_text().strip().splitlines()[-1])['score'])if b.exists() else None
    o=out/(k+'.out')
    with inp.open('rb')as src,o.open('wb')as sink:
      a=sp.run([str(exe)]+sys.argv[5:],stdin=src,stdout=sink,stderr=sp.PIPE,text=True)
    score=0
    if not a.returncode:
      res=sp.check_output([str(root/'Astra_research/reproduce/local_scorer'),str(inp),str(o)]).decode()
      score=float(res.split('points: ')[1])
    line=[k,r['type'],r['n'],a.returncode,score,warm,score-warm if warm else None,*a.stderr.strip().split()]
    print(*line,flush=True);w.writerow(line);f.flush()
