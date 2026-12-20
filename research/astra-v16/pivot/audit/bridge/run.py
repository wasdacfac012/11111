"""Compile a transient read-only trace hook into an exact frozen source copy."""
from pathlib import Path
import subprocess as sp, tempfile,hashlib,random,sys
here=Path(__file__).resolve().parent
source=(Path(sys.argv[1]) if len(sys.argv)>1 else here/'frozen.inc').resolve()
def fixed(x):return '%d.%03d'%divmod(x,1000)
def make(seed,n,family):
    r=random.Random(seed); order=r.sample(range(n),n); jobs=[]
    initial=r.randint(1,400)
    for i in range(n):
        f=r.randint(1,500);tok=5*f if family=='flat' else r.randint(0,1500)
        jobs.append((fixed(r.randint(1,100000)),tok,f,r.randint(1,100)))
    cap=0;count=initial
    for x in order:
        _,t,f,c=jobs[x];cap+=f*count+t*c;count+=t
    if family in ('free','flat'):cap*=3
    arcs=[[' '.join(fixed(r.randrange(v+1))for y in order)for x in order] for v in (100000,1000)]
    edges=[]
    if family in ('chains','cross','tight','unique'):
        step=1 if family=='unique' else 2
        edges=[(x,y)for x,y in zip(order,order[step:])]
        if family in ('tight','cross'):
            for i,x in enumerate(order):
                for y in order[i+1:]:
                    if (x,y)not in edges and r.random()<0.25:edges.append((x,y))
    windows=[]
    for i in range(n):
        j=order.index(i)+1
        if family in ('free','unique','chains'):a,b=1,n
        elif family=='tight':a,b=max(1,j-r.randint(0,1)),min(n,j+r.randint(0,1))
        else:a,b=r.randint(1,j),r.randint(j,n)
        windows.append(f'{a} {b}')
    return '\n'.join([f'{n} {initial} {cap}',*[' '.join(map(str,t)) for t in jobs],*arcs[0],*arcs[1],str(len(edges)),*[f'{x+1} {y+1}'for x,y in edges],*windows])+'\n'
with tempfile.TemporaryDirectory()as tmp:
    tmp=Path(tmp);text=source.read_text()
    needle='tv+=abs(b-prob);'
    assert text.count(needle)==1
    # Record a temporary copy of each computed posterior. No recurrence changes.
    (tmp/'observed.hpp').write_text(text.replace(needle,needle+'::probe[t][u]=prob;'))
    exe=tmp/'check'
    sp.run(['g++','-O2','-std=c++17','-I'+str(tmp),'-I'+str(here/'../../bridge'),str(here/'test.cpp'),'-o',exe],check=True)
    print('source',source.name,hashlib.sha256(source.read_bytes()).hexdigest(),flush=True)
    table=['seed,family,n,k,T,phase,scheduled,walks,permutations,projected,budget_ok,neg_price,pos_price,chain_err,walk_err,gradient_err,priced_err,min_unary_slack,min_gap,min_prefix_gap,min_log_gap,upper,actual']
    for j,family in enumerate(('free','flat','unique','chains','cross','tight','windows')):
        for n in range(2,8):
            seed=326000+j*100+n
            raw=make(seed,n,family)
            result=sp.run([exe,str(seed),family],input=raw,text=True,stdout=sp.PIPE,stderr=sp.PIPE)
            if result.returncode:
                print(seed,family,result.stderr);sys.exit(1)
            table+=result.stdout.splitlines()
    (here/'result.csv').write_text('\n'.join(table)+'\n')
    import csv
    rows=list(csv.DictReader(table));assert len(rows)==210
    print('cases',len(rows)//5,'states',len(rows))
    for key in 'scheduled walks permutations projected budget_ok neg_price pos_price'.split():
        print('sum',key,sum(int(r[key])for r in rows))
    for key in 'chain_err walk_err gradient_err priced_err'.split():print('max',key,max(float(r[key])for r in rows))
    for key in 'min_unary_slack min_gap min_prefix_gap min_log_gap'.split():print('min',key,min(float(r[key])for r in rows))
    print('min actual upper gap',min(float(r['upper'])-float(r['actual'])for r in rows))
