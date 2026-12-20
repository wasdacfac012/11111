"""Offline verification of released E records. Never invokes a solver."""
import ast,csv,hashlib,json,re,sys
from collections import Counter
from decimal import Decimal as D,getcontext
from pathlib import Path
getcontext().prec=48
here=Path(__file__).resolve().parent;root=here.parents[1]
reg=root/'validation/E/results'
def js(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def milli(x):
    v=1000*D(x.decode()); assert v==int(v);return int(v)
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def graph(n,prec,win,jobs,initial,cap):
    lo,hi=map(list,zip(*win))
    pred=[[] for _ in win];post=[[] for _ in win]
    for x,y in prec:pred[y].append(x);post[x].append(y)
    deg=list(map(len,pred));topo=[i for i in range(n) if not deg[i]]
    before=[0]*n;after=[0]*n
    for x in topo:
        lo[x]=max(lo[x],1+before[x].bit_count())
        for y in post[x]:
            before[y]|=before[x]|(1<<x);lo[y]=max(lo[y],lo[x]+1);deg[y]-=1
            if not deg[y]:topo.append(y)
    assert len(topo)==n
    for x in reversed(topo):
        hi[x]=min(hi[x],n-after[x].bit_count());assert lo[x]<=hi[x]
        for y in pred[x]:
            after[y]|=after[x]|(1<<x);hi[y]=min(hi[y],hi[x]-1)
    # Compute transitive closure width independently of structural classifier.
    mt=[-1]*n
    def grow(x):
        nonlocal seen
        while (opts:=after[x]&~seen):
            low=opts&-opts;seen|=low;y=low.bit_length()-1
            if mt[y]<0 or grow(mt[y]):mt[y]=x;return True
        return False
    for x in reversed(topo):seen=0;grow(x)
    width=mt.count(-1)
    # Direct edge matching uses source order and first-free preference.
    mt=[-1]*n
    def aug(x):
        if x in used:return False
        used.add(x)
        for y in post[x]:
            if mt[y]<0:mt[y]=x;return True
        for y in post[x]:
            if aug(mt[y]):mt[y]=x;return True
        return False
    for x in topo:used=set();aug(x)
    lengths=[1]*n
    for x in topo:
        if mt[x]>=0:lengths[x]=lengths[mt[x]]+1
    chains=mt.count(-1);longest=max(lengths)
    _,a,b,_=jobs[0]
    flat=all(t*b==a*f for q,t,f,p in jobs)
    free=not prec and all((l,h)==(1,n) for l,h in win)
    smith=sum(t*p+initial*f for q,t,f,p in jobs)
    for i,(_,t,f,_) in enumerate(jobs):
        smith+=sum(min(t*g,s*f) for _,s,g,_ in jobs[:i])
    span=sum(h-l+1 for l,h in zip(lo,hi))/n**2
    diff=[0]*(n+2)
    for l,h in zip(lo,hi):diff[l]+=1;diff[h+1]-=1
    active=s=0
    for z in diff:s+=z;active=max(s,active)
    branch='v10repo'
    if n>18:
        if flat:branch='flat'
        elif free:branch='free'
        elif prec and n>=100 and span>.28 and 2<=chains<=16 and longest<=121 and smith/cap<.976:branch='lattice'
        elif prec and smith/cap>=.996 and active>64:branch='tight'
    return dict(n=n,edges=len(prec),width=width,direct_chains=chains,longest=longest,span=round(span,9),active=active,smith=smith,cap=cap,branch_expected=branch)

summary=js(reg/'summary.json')
config=js(reg/'meta.json')
source=Path(sys.argv[1])
names=sorted(config['names']);cpus=config['cpus']
assert config['seeds']==[15076213,21845899] and config['limit']==4.30 and config['memory']==262144
assert len(set(cpus))==len(cpus)
assert config['runner']==sha(root/'validation/paired.py')
locked={k:h for h,k in (s.split() for s in (reg.parent/'frozen.sha256').read_text().splitlines())}
assert config['exes']['candidate']==locked['../scratch/v16e/exact'] and config['scorer']==locked['../scratch/Astra_research/reproduce/local_scorer']
assert config['exes']['baseline']==locked['../scratch/v15']
assert config['names']=={k[:-3]:h for h,k in (s.split() for s in (reg.parent/'inputs.sha256').read_text().splitlines())}
for k,h in locked.items():
    if not k.startswith('../scratch/') or (root/k).exists():assert sha(root/k)==h
print('frozen baseline V15a, candidate V16e, scorer, runner and input manifest verified')
rr=read(reg/'runs.csv');cs=read(reg/'cases.csv')
assert len(rr)==4*len(names)==len(list((reg/'runs').glob('*.json')))
assert sorted(r['case']for r in cs)==names
rows=[];modes=Counter();failures=[];indicators=[]
for idx,name in enumerate(names):
    path=source/(name+'.in')
    assert sha(path)==config['names'][name]
    a=path.read_bytes().splitlines()
    n,init,cap=map(int,a[0].split());e=int(a[3*n+1])
    assert len(a)==4*n+2+e
    jobs=[(milli(t[0]),*map(int,t[1:]))for t in(map(bytes.split,a[1:n+1]))]
    arcs=[[v.split() for v in a[k*n+1:(k+1)*n+1]] for k in (1,2)]
    prec=[tuple(int(y)-1 for y in x.split()) for x in a[3*n+2:3*n+2+e]]
    win=[tuple(map(int,x.split())) for x in a[-n:]]
    info=graph(n,prec,win,jobs,init,cap)
    case,=[t for t in cs if t['case']==name]
    for rd in [1,2]:
        pair=['baseline','candidate']
        if (rd-1+int(hashlib.sha256(name.encode()).hexdigest(),16))%2:pair.reverse()
        for pos,ver in enumerate(pair,1):
            stem=reg/'runs'/f'{idx:03d}-{rd}-{ver}'
            raw=js(stem.with_suffix('.json'))
            row,=[r for r in rr if (r['case'],r['version'],int(r['round']))==(name,ver,rd)]
            assert all(('' if raw[k]is None else str(raw[k]))==v for k,v in row.items())
            assert raw['seed']==config['seeds'][rd-1] and raw['cpu']==cpus[idx%len(cpus)] and raw['order']==pos
            assert D(raw['points'])==D(case[ver+str(rd)])
            ext=raw['wall'];rss=raw['rss']
            assert rss==int(stem.with_suffix('.rss').read_text().strip().removesuffix(r'\n'))
            output=stem.with_suffix('.out')
            assert sha(output)==raw['output']
            status='OK'
            if raw['exit']=='timeout' or ext>4.3:status='TIME'
            elif rss>262144:status='MEM'
            elif raw['exit']!=0:status='EXIT'
            elif raw['status']=='AUDIT_ERROR':
                assert stem.with_suffix('.error').exists()
                status='AUDIT_ERROR'
            else:
                check=dict(v.split(': ',1)for v in stem.with_suffix('.check').read_text().splitlines()if ': ' in v)
                if check.get('valid')!='yes':status='INVALID'
            assert status==raw['status'],(name,ver,rd,status,raw['status'])
            text=stem.with_suffix('.err').read_text()
            labels=re.findall(r'fused branch=(\w+)',text)
            branch=labels[-1] if labels else ''
            reports=[json.loads(v) for v in text.splitlines() if v.startswith('{"proof"') and v.endswith('}')]
            report=reports[-1]if reports else {}
            mode=report.get('mode','');err=''
            if status!='OK':
                failures.append((name,rd,ver,status))
                assert D(raw['points'])==0
            else:
                assert branch==info['branch_expected']and report['width']==info['width'],(name,branch,info,report)
                assert bool(report['global_exact'])==(report['proof']=='GLOBAL_OPTIMUM')
                if report['rss_kib']>rss or report['wall']>ext+1e-6:indicators.append((name,ver,rd,ext,rss,report))
                order=[int(x)-1 for x in output.read_text().split()]
                assert sorted(order)==list(range(n))
                ix={x:i for i,x in enumerate(order,1)}
                assert all(ix[x]<ix[y]for x,y in prec)
                assert all(l<=ix[i]<=h for i,(l,h) in enumerate(win))
                bill=quality=right=0
                for x in reversed(order):
                    q,t,f,p=jobs[x];quality+=q;bill+=t*(p+right);right+=f
                bill+=init*right
                gain,risk=[sum(milli(m[x][y])for x,y in zip(order,order[1:]))for m in arcs]
                assert bill<=cap and (bill,gain,risk)==(raw['cost'],raw['gain'],raw['risk'])
                assert int(check['cost'].split()[0])==bill and (gain,risk)==tuple(int(1000*D(check[z]))for z in ('gain','risk'))
                den=quality+100000*(n-1)
                z=(D(100)*(quality+gain)/den if den else D(100))*(-D(bill)/cap-D(risk)/500000).exp()
                err=abs(z-D(raw['points']))
                assert err<=D('5.01e-11')and D(check['points'])==D(raw['points'])
                assert abs(z-D(raw['decimal']))<D('1e-24') and abs(z-D(str(report['score'])))<D('5.1e-11')
            modes[ver,branch,mode]+=1
            rows.append(dict(case=name,round=rd,version=ver,order=pos,seed=raw['seed'],cpu=raw['cpu'],status=status,exit=raw['exit'],**info,classified=branch,mode=mode,claim=report.get('proof',''),cost=raw['cost'],gain=raw['gain'],risk=raw['risk'],points=raw['points'],score_error=err,wall_s=ext,rss_KiB=rss,internal_wall_s=report.get('wall',''),internal_rss_KiB=report.get('rss_kib',''),input_sha=config['names'][name],output_sha=raw['output'],record=str(stem.relative_to(root))))
    for ver in ['baseline','candidate']:assert D(case[ver])==(D(case[ver+'1'])+D(case[ver+'2']))/2
    assert D(case['delta'])==D(case['candidate'])-D(case['baseline'])
assert summary['status']==Counter(r['status']for r in rows)
assert max(r['wall_s']for r in rows)==summary['max_wall']and max(r['rss_KiB']for r in rows)==summary['max_rss']
for group in set(r['case'].split('/')[0]for r in cs):
    subset=[r for r in cs if r['case'].split('/')[0]==group]
    for k,v in summary[group].items():assert D(v)==sum(D(r[k])for r in subset)
paired=(reg.parent/'paired.log').read_text().splitlines()
assert ast.literal_eval(paired[-1])==summary
assert Counter(tuple(line.split()) for line in paired[:-1])==Counter(tuple(str(r[k])for k in ('case','round','version','points','wall_s','status'))for r in rows)
for g in ('ordinary','stressE'):
    for v in ('baseline','candidate'):
        pool=[x for x in rows if x['case'].startswith(g+'/') and x['version']==v]
        print(g,v,len(pool),max(x['wall_s']for x in pool),max(x['rss_KiB']for x in pool),dict(Counter(x['mode']for x in pool)))
    weighted={x['case']for x in pool if x['mode']=='weighted'}
    print('weighted cases',sorted(weighted),'delta',sum(D(r['delta'])for r in cs if r['case'] in weighted))
with (here/'Echeck.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('cases',len(names),'cpus',cpus,'status',summary['status'],'failures',failures)
print('resource flags',len(indicators),indicators[:2])
for ver in ['baseline','candidate']:
    pool=[r for r in rows if r['version']==ver]
    print(ver,'wall',max(x['wall_s']for x in pool),'rss',max(x['rss_KiB']for x in pool),'max_error',max(x['score_error']or 0 for x in pool))
    print({b+'/'+m:k for (v,b,m),k in sorted(modes.items())if v==ver})
    print('claims',dict(Counter(r['claim']for r in pool)))
