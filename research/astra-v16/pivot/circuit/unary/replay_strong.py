import pathlib,resource,subprocess as sp,zipfile,time,sys,csv
from decimal import Decimal as D
root=pathlib.Path('../../../../scratch')
def limit():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
w=csv.writer(sys.stdout);w.writerow('case,mode,width,prior_first,base,score,delta,wall,status'.split(','))
with zipfile.ZipFile('routes_strong.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
 for r in csv.DictReader(open('base.csv')):
   if r['mode']!='1':continue
   src=root/'I/inputs'/(r['case']+'.in')
   dest=root/('unary_'+r['case']+'.out')
   t=time.monotonic()
   with src.open('rb') as f,dest.open('wb') as o:
      p=sp.run([sys.argv[1],'1','450'],stdin=f,stdout=o,stderr=sp.PIPE,preexec_fn=limit)
   t=time.monotonic()-t
   cor=sp.run([root/'Astra_research/reproduce/local_scorer',src,dest],capture_output=True,text=True)
   status='ok' if cor.stdout.startswith('valid: yes') else 'invalid'
   score=D(cor.stdout.split()[-1]) if status=='ok' else D(0)
   w.writerow([r['case'],'1','450',r['prior_first'],r['score'],score,score-D(r['score']),round(t,5),status]);sys.stdout.flush()
   z.write(dest,dest.name);z.writestr(r['case']+'.log',p.stderr);z.writestr(r['case']+'.verdict',cor.stdout)
