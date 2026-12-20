from pathlib import Path
import re,sys,csv,zipfile,subprocess as sp
from decimal import Decimal as R
root=Path(__file__).resolve().parent
calc,inp,out=map(Path,sys.argv[1:4])
methods=list(zip(*[iter(sys.argv[4:])]*2))
assert methods
records={x['case']:x for x in csv.DictReader((inp/'manifest.csv').open())}
def score(file):
 r=sp.run([calc.resolve(),case,file],text=True,capture_output=True)
 assert 'valid: yes'in r.stdout,(case,file,r.stdout)
 return R(re.search(r'points: ([0-9.]+)',r.stdout)[1])
with (root/'cases.csv').open('w')as g,zipfile.ZipFile(root/'outputs.zip','w',compression=8)as z:
 w=csv.writer(g);w.writerow('instance group n algorithm initial score delta sec explored closed legal'.split())
 for f in sorted(out.glob('???.out')):
    x=f.stem;i='V'+x;c=records[i];case=inp/'inputs'/(i+'.in')
    b=score(f)
    for nm in ('out','log'):
        path=f.with_suffix('.'+nm);z.write(path,path.name)
    for name,ex in methods:
        path=f.with_suffix('.'+name);log=f.with_suffix('.'+ex)
        z.write(path,path.name);z.write(log,log.name)
        h=score(path);a=log.read_text().strip().split()
        assert abs(R(a[0])-b)<R('1e-8')
        row=['','',''] if name=='relay' else a[-4:-1]
        assert abs(R(a[-(2 if name=='relay' else 5)])-h)<R('1e-8')
        w.writerow([i,c['type'],c['n'],name,b,h,h-b,a[-1],*row]);g.flush()
