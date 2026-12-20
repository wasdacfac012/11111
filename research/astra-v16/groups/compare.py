from pathlib import Path
import csv,sys,subprocess as sp,resource
root=Path(sys.argv[1]).resolve();base=Path(__file__).parent
width=int(sys.argv[2]);folder=base/('dev'+str(width))
folder.mkdir(exist_ok=True)
def used():
 s=resource.getrusage(resource.RUSAGE_CHILDREN)
 return s.ru_utime+s.ru_stime
with (folder/'cases.csv').open('w')as f:
 w=csv.writer(f);w.writerow('case n baseline treatment delta base_cpu treatment_cpu'.split())
 for r in csv.DictReader(open(root/'I/manifest.csv')):
    if r['type']!='band':continue
    pts=[];cpu=[];case=r['case'];src=root/f'I/inputs/{case}.in'
    for v in ['base','group']:
      with src.open('rb') as inp:
       c=used();a=sp.run([root/(v+'.gh'),'100',str(width)],stdin=inp,capture_output=True)
       cpu.append(used()-c)
      if a.returncode:
       print(v,case,a.returncode,a.stderr[:160]);pts.append(0);continue
      target=folder/(case+'_'+v+'.out');target.write_bytes(a.stdout)
      target.with_suffix('.log').write_bytes(a.stderr)
      out=sp.check_output([root/'Astra_research/reproduce/local_scorer',src,target]).decode()
      pts.append(float(out.split('points: ')[1]))
    row=[case,r['n'],*pts,pts[1]-pts[0],*cpu]
    w.writerow(row);f.flush();print(*row,flush=True)
