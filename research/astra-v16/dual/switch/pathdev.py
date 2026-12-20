import csv,resource,sys,zipfile,time,subprocess as sp
from pathlib import Path
from decimal import Decimal as D
base=Path('../..')
scratch=Path('../../../scratch')
scorer=scratch/'Astra_research/reproduce/local_scorer'
def limit():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
meta={r['case']:r for r in csv.DictReader((scratch/'I/manifest.csv').open())}
sets={'open':'005 008 009 010 013 017 053 063 073','flat':'002 003 012 018 021 058 059','chain':'001 006 015 020 025 054 072'}
def parents(k,group):
    candidates=[Path('../replay/warm')/(k+'.out'),base/'open/eval'/(k+'.base')]
    for path in candidates:
      if path.exists():yield path.read_text()
    if group=='open':
        for line in (base/'open/archive'/(k+'.txt')).read_text().splitlines():
          row=line.split()
          if len(row)>2:yield ' '.join(str(int(x)+1) for x in row)
        for name in ('../tree/routes.zip','../temporal/routes.zip','../entropy/routes.zip','../entropy/routes6.zip'):
          with zipfile.ZipFile(name) as z:
            for x in sorted(z.namelist()):
              if x.endswith(k+'.out'):yield z.read(x).decode()
    else:
        folder=base/'open'/('chain1600' if group=='chain' else 'flats1')
        for f in sorted(folder.glob(k+'*.out')):yield f.read_text()
w=csv.writer(sys.stdout)
w.writerow('case,type,n,m,bestparent,score,delta,status,parents,runs,nodes,score_bounds,leaves,wins,structural_blocks,max_variables,cutoffs,internal,wall,cpu'.split(','))
branch=sys.argv[1] if len(sys.argv)>1 else 'orbit'
steps=int(sys.argv[2]) if len(sys.argv)>2 else 512
with zipfile.ZipFile(branch+'.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
 for group,ids in sets.items():
  for k in ids.split():
    info=meta['V'+k];n=int(info['n']);route=[]
    for s in parents(k,group):
      a=tuple(map(int,s.split()))
      assert sorted(a)==list(range(1,n+1)),(k,a[:4],len(a))
      if a not in route:route.append(a)
    pool=scratch/(branch+k+'.parents')
    pool.write_text(''.join(' '.join(map(str,row))+'\n' for row in route))
    output=scratch/(branch+k+'.out')
    ll=scratch/(branch+k+'.log')
    inp=scratch/'I/inputs'/('V'+k+'.in')
    a=resource.getrusage(resource.RUSAGE_CHILDREN)
    t=time.monotonic()
    with inp.open('rb') as fi,output.open('wb') as fo,ll.open('wb') as ff:
      p=sp.run([scratch/('d'+branch),pool,str(steps),'15076213'],stdin=fi,stdout=fo,stderr=ff,preexec_fn=limit)
    wall=time.monotonic()-t
    q=resource.getrusage(resource.RUSAGE_CHILDREN)
    assert p.returncode==0,(k,p.returncode,ll.read_text())
    old,sim,*fields=ll.read_text().split()
    old=D(old).quantize(D('.0000000001'))
    v=sp.check_output([scorer,inp,output],text=True)
    assert v.startswith('valid: yes'),(k,v)
    s=D(v.split()[-1])
    assert abs(s-D(sim))<D('.000000001')
    w.writerow(['V'+k,group,n,info['m'],old,s,s-old,'OK',*fields,round(wall,5),round(q.ru_utime+q.ru_stime-a.ru_utime-a.ru_stime,5)])
    sys.stdout.flush()
    for f in [pool,ll,output]:z.write(f,f.name)
