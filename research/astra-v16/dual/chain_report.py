from pathlib import Path
import csv,sys,zipfile
base={r['case']:r for r in csv.DictReader(Path('../../open/chain1.csv').open())}
I=Path('../../../scratch/I')
meta={r['case']:r for r in csv.DictReader((I/'manifest.csv').open())}
out=csv.writer(sys.stdout);out.writerow("variant,case,n,m,type,reward,budget,sha256,baseline,score,delta,cpu0,cpu,wall,status".split(','))
with zipfile.ZipFile('routes.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
 for name in sys.argv[1:]:
    p=list(csv.DictReader(open(name+'.csv')));score=cpu=0
    for row in p:
       i=row['case'];r=meta['V'+i];b=base[i];v=float(row['score'])-float(b['score0'])
       out.writerow([name,r['case'],r['n'],r['m'],r['type'],r['reward'],r['budget'],r['sha256'],b['score0'],row['score'],round(v,10),b['cpu0'],row['cpu'],row['wall'],row['status']])
       score+=v;cpu+=float(row['cpu'])
       for ext in ('.log','.out'):
           f=I.parent/(name+i+ext)
           if f.exists():z.write(f,f.name)
    print(name,len(p),round(score,10),round(cpu,5),file=sys.stderr)
