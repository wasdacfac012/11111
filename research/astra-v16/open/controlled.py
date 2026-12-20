from pathlib import Path
import csv,subprocess,tempfile,re
root=Path('../../scratch')
def once(case):
    files=['clock','adaptive','reserve']
    src=root/'s03'/'inputs'/('S03-'+case[1:]+'.in') if case.startswith('S') else root/'I'/'inputs'/('V'+case+'.in')
    p=list(map(int,(Path('archive')/(case+'.txt')).read_text().splitlines()[0].split()))
    with tempfile.NamedTemporaryFile('w') as f:
        print(*(a+1 for a in p),file=f);f.flush()
        baseline=float(subprocess.check_output([root/'Astra_research'/'reproduce'/'local_scorer',src,f.name],text=True).split()[-1])
    out={'case':case,'n':len(p),'base':baseline}
    for name in files:
        s=(Path(name+'-dev')/(case+'.log')).read_text().splitlines()
        if len(s)<2 or 'seq' not in s[1]:continue
        trace=s[1]
        width,completed=map(int,re.search(r'w(\d+) .*?seq(\d+)',trace).groups())
        value=float(trace.split('best')[-1])
        out[name+'_steps']=completed
        if completed==len(p) and width==430:
            out[name+'_first']=value
            out[name+'_delta']=round(value-baseline,9)
    return out
rows=list(map(once,('005','008','009','S01','S08','S11','S14','S21','S24')))
with open('controlled.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
    w.writeheader();w.writerows(rows)
for k in ('clock','adaptive','reserve'):
    v=[r[k+'_delta']for r in rows if k+'_delta'in r]
    print(k,len(v),sum(v),sum(x>1e-6 for x in v),sum(x<-1e-6 for x in v))
