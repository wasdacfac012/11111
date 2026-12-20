#!/usr/bin/env python3
"""Hash-check frozen input manifest; run both solvers adjacently on the same core."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
import hashlib
import json
import os
from pathlib import Path
import random
import re
import signal
import subprocess as sp
import time
from collections import defaultdict

def sha(p):
    with p.open('rb') as file:
        return hashlib.file_digest(file, 'sha256').hexdigest()

def read_manifest(manifest):
    root = manifest.resolve().parent
    out = {}
    for line in manifest.read_text().splitlines():
        hash_, name = line.split(maxsplit=1)
        name = name.lstrip('*')
        path = root / name
        assert path.resolve().is_relative_to(root), name
        assert name not in out and sha(path) == hash_, name
        out[name] = path
    assert out
    return out

def compile_solver(src, exe, std, seed_method, opt, native):
    raw = src.read_text()
    if seed_method == 'literal':
        before = '=20261208;'
        after = '=getenv("ROUTE_SEED")?strtoull(getenv("ROUTE_SEED"),nullptr,10):20261208;'
        if raw.count(before) != 1:
            raise ValueError(f'{src}: seed literal is not unique; select an explicit seed method')
        raw = raw.replace(before, after)
    built = exe.with_suffix('.cpp')
    built.write_text(raw)
    sp.run(['g++','-std='+std,'-O'+str(opt),*(['-march=native'] if native else []),str(built),'-o',str(exe)], check=True)

def run_solver(command, inp, out, err, rss, cpu, seed, hard, seed_method, solver_time):
    env = {**os.environ, 'LC_ALL':'C', 'ROUTE_SEED':str(seed)}
    if solver_time is not None:
        env['ROUTE_SECONDS']=str(solver_time)
        if seed_method in ('argv','argv-time'):
            command = [*command, str(solver_time)]
    if seed_method in ('argv','argv-time'):
        command = [*command, str(seed)]
    # Set address space and CPU limits inside the independent solver shell.
    cmd = ['taskset','-c',str(cpu),
           'bash','-c','ulimit -v 262144; ulimit -t 5; exec "$@"','solver',*command]
    t = time.monotonic()
    with inp.open('rb') as i, out.open('wb') as o, err.open('wb') as e:
        proc = sp.Popen(cmd, stdin=i, stdout=o, stderr=e, start_new_session=True, env=env)
        timed_out = False
        while True:
            pid, status, usage = os.wait4(proc.pid, os.WNOHANG)
            if pid:
                break
            remaining = hard - (time.monotonic()-t)
            if remaining <= 0:
                timed_out = True
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                _, status, usage = os.wait4(proc.pid, 0)
                break
            time.sleep(min(0.002, remaining))
        elapsed = time.monotonic()-t
        proc.returncode = os.waitstatus_to_exitcode(status)
    rss.write_text(str(usage.ru_maxrss)+'\\n')
    return 'timeout' if timed_out else proc.returncode, elapsed, usage.ru_maxrss

def independent(file,out):
    fields=iter(file.read_text().split())
    n,l,b=(int(next(fields)) for i in range(3))
    def milli():
        a,_,c=next(fields).partition('.')
        assert len(c)<=3
        return int(a)*1000+int(c.ljust(3,'0'))
    tok=[];pin=[];q=cost=0
    for _ in range(n):
        q+=milli();tok.append(int(next(fields)));pin.append(int(next(fields)))
        cost+=tok[-1]*int(next(fields))
    p=[int(x)-1 for x in out.read_text().split()]
    assert sorted(p)==list(range(n))
    pos=[0]*n
    for i,j in enumerate(p):
        pos[j]=i+1;cost+=l*pin[j];l+=tok[j]
    assert cost<=b
    def arcs():
        t=0
        for i in range(n):
            j=p[pos[i]] if pos[i]<n else n
            for a in range(j):next(fields)
            if j<n:
                t+=milli()
                for a in range(j+1,n):next(fields)
        return t
    g,r=arcs(),arcs()
    for _ in range(int(next(fields))):
        assert pos[int(next(fields))-1]<pos[int(next(fields))-1]
    for x in pos:assert int(next(fields))<=x<=int(next(fields))
    assert next(fields,None)==None
    den=q+100000*(n-1)
    z=(Decimal(100)*(q+g)/(den or 1) if den else Decimal(100))*(-Decimal(cost)/b-Decimal(r)/500000).exp()
    return dict(cost=cost,gain=g,risk=r,decimal=str(z))

def run():
    import sys,platform
    source,check,v0,v1,where,category,cores=sys.argv[1:]
    root=Path(source);dest=Path(where)
    variants={'baseline':Path(v0).resolve(),'candidate':Path(v1).resolve()}
    cpus=list(map(int,cores.split(',')));seeds=[15076213,21845899]
    assert set(cpus)<=os.sched_getaffinity(0) and len(cpus)==len(set(cpus))
    if category=='S03':
        cases={r['case']:root/'inputs'/(r['case']+'.in') for r in csv.DictReader(open(Path(__file__).with_name('adaptive_bounds.csv')))}
        for r in csv.DictReader(open(Path(__file__).with_name('adaptive_bounds.csv'))):assert sha(cases[r['case']])==r['input_sha']
        assert len(cases)==25
    else:
        files=read_manifest(root/'inputs.sha256')
        cases={k[:-3]:v for k,v in files.items() if k.split('/')[0] in category.split(',')}
        assert len(cases)==25*len(category.split(','))
    names=sorted(cases)
    dest.mkdir(parents=True,exist_ok=False)
    (dest/'runs').mkdir()
    meta=dict(names={k:sha(v)for k,v in cases.items()},exes={k:sha(v)for k,v in variants.items()},cpus=cpus,seeds=seeds,scorer=sha(Path(check)),runner=sha(Path(__file__)),host=platform.platform(),compiler=sp.check_output(['g++','--version'],text=True).splitlines()[0],limit=4.30,memory=262144,argv_time=4.12)
    (dest/'meta.json').write_text(json.dumps(meta,indent=2))
    def worker(cpu,chunk,rnd):
        for index in chunk:
            name=names[index];f=cases[name];order=list(variants)
            if (rnd+int(hashlib.sha256(name.encode()).hexdigest(),16))%2:order.reverse()
            for i,v in enumerate(order):
                stem=dest/'runs'/f'{index:03}-{rnd+1}-{v}'
                out=stem.with_suffix('.out')
                code,wall,mem=run_solver([str(variants[v])],f,out,stem.with_suffix('.err'),stem.with_suffix('.rss'),cpu,seeds[rnd],4.30,'argv-time',4.12)
                a=dict(case=name,round=rnd+1,seed=seeds[rnd],version=v,order=i+1,cpu=cpu,status='OK',exit=code,wall=round(wall,6),rss=mem,output=sha(out),points='0',cost=None,gain=None,risk=None,decimal=None)
                if code=='timeout' or wall>4.30:a['status']='TIME'
                elif mem>262144:a['status']='MEM'
                elif code!=0:a['status']='EXIT'
                else:
                    try:
                        result=sp.run(['taskset','-c',str(cpu),str(Path(check).resolve()),f,out],capture_output=True,text=True,timeout=12)
                        stem.with_suffix('.check').write_text(result.stdout)
                        t=dict(x.split(': ',1)for x in result.stdout.splitlines()if ': ' in x)
                        if result.returncode!=0 or t['valid']!='yes':a['status']='INVALID'
                        else:
                            audit=independent(f,out)
                            assert abs(Decimal(audit['decimal'])-Decimal(t['points']))<=Decimal('5.01e-11')
                            assert audit['cost']==int(t['cost'].split()[0])
                            a.update(audit,points=t['points'])
                    except Exception as ex:
                        a['status']='AUDIT_ERROR';stem.with_suffix('.error').write_text(repr(ex))
                stem.with_suffix('.json').write_text(json.dumps(a))
                print(name,rnd+1,v,a['points'],a['wall'],a['status'],flush=True)
    with ThreadPoolExecutor(len(cpus)) as pool:
        for rnd in range(2):
            jobs=[pool.submit(worker,cpu,range(k,len(names),len(cpus)),rnd)for k,cpu in enumerate(cpus)]
            for job in jobs:job.result()
    data=[json.loads(p.read_text()) for p in sorted((dest/'runs').glob('*.json'))]
    assert len(data)==4*len(names)
    def write(name,rows):
        with (dest/name).open('w') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    write('runs.csv',data)
    table=[];summary={}
    limits={r['case']:Decimal(r['upper']) for r in csv.DictReader(open(Path(__file__).with_name('adaptive_bounds.csv')))}
    for case in names:
        row=dict(case=case)
        for v in variants:
            a,b=[d for d in data if d['case']==case and d['version']==v]
            assert a['order']!=b['order'] and a['cpu']==b['cpu'] and a['round']==1 and b['round']==2
            row[v+'1']=Decimal(a['points']);row[v+'2']=Decimal(b['points'])
            row[v]=(row[v+'1']+row[v+'2'])/2
        row['delta']=row['candidate']-row['baseline']
        if case in limits:row.update(upper=limits[case],gap=limits[case]-row['candidate'])
        table.append(row)
    write('cases.csv',table)
    for group in sorted(set(x['case'].split('/')[0]if '/' in x['case']else 'S03' for x in table)):
        rows=[x for x in table if x['case'].startswith(group)]
        summary[group]={k:str(sum(r[k]for r in rows))for k in rows[0]if k!='case'}
    summary['status']={k:sum(d['status']==k for d in data)for k in set(d['status']for d in data)}
    summary['max_wall']=max(d['wall']for d in data);summary['max_rss']=max(d['rss'] for d in data)
    (dest/'summary.json').write_text(json.dumps(summary,indent=2));print(summary)
if __name__=='__main__':run()
