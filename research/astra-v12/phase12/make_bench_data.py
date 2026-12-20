#!/usr/bin/env python3
"""Independent synthetic data generation with old templates. No solution input is passed to solvers."""
from pathlib import Path
import sys, os, csv, json, secrets, hashlib, argparse
import importlib.util
import numpy as np
BASE=Path(__file__).resolve().parent
OLD=BASE.parent/'old'/'Astra_V11_samples.py'
spec=importlib.util.spec_from_file_location('v11_data',OLD)
mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)

def emit(root, cases):
    if root.exists(): raise FileExistsError(root)
    (root/'inputs').mkdir(parents=True)
    (root/'witnesses').mkdir()
    rows=[]
    for body,witness,meta in cases:
        (root/'inputs'/f"{meta['case']}.in").write_bytes(body)
        (root/'witnesses'/f"{meta['case']}.out").write_bytes(witness)
        rows.append(meta)
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with (root/'manifest.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,cols,lineterminator='\n');w.writeheader();w.writerows(rows)
    print(root,len(rows),"manifest_sha256",mod.digest((root/'manifest.csv').read_bytes()))

def selected(key,tag,group,template_ids,role):
    recipes={(r['group'],r['template']):r for r in mod.recipes()}
    for t in template_ids:
        d=recipes[group,f"{t:02}"]
        nmid=int(d['nmid'])
        # independent draws around the template center, permitting all legitimate sizes.
        case=f'{tag}-{t:02}'
        zr=mod.rng(key,case+'-size')
        n=int(zr.integers(max(2,int(nmid*.9)),min(500,int(nmid*1.1))+1))
        b,w,m=mod.instance(key,case,t,n,d);m['role']=role
        yield b,w,m

def stress(key,tag,role):
    # New tests supplement, not replace, ordinary old-template instances.
    # Label, n, window type, graph degree, job shape, reward dependence, budget headroom.
    cases=[
        ('full500',500,'full',0,'mixed','range',.7),
        ('flat500',500,'medium',.48,'equal','spike',.4),
        ('medium500',500,'medium',.4,'mixed','spike',.5),
        ('dense450',450,'wide',11,'mixed','range',.45),
        ('tight500',500,'medium',.8,'mixed','range',.00005),
        ('chain480',480,'wide',1.05,'chain','paired',.35),
        ('narrow500',500,'narrow',2,'mixed','range',.4),
        ('correlated300',300,'medium',1,'mixed','exactcorr',.4),
        ('tiny2',2,'full',0,'mixed','exactcorr',0),
        ('tiny9',9,'wide',1.3,'mixed','exactcorr',.2),
        ('zero_gain12',12,'medium',.5,'mixed','zero',0),
        ('free70',70,'full',0,'mixed','range',.5)]
    for no,(typ,n,wmode,degree,jmode,rmode,reserve) in enumerate(cases,1):
        case=f'{tag}-{no:02}'
        z=mod.rng(key,case); path=z.permutation(n)
        q=z.integers(0,100001,n,dtype=np.int64)
        tok=z.integers(0,50001,n,dtype=np.int64)
        fee=z.integers(1,10001,n,dtype=np.int64)
        pout=z.integers(1,10001,n,dtype=np.int64)
        if jmode=='equal':tok=fee*4
        L=int(z.integers(1,200001))
        # For tight budget tests, latent witness near Smith ordering.
        if reserve<.001:
            s=np.argsort(tok/fee,kind='stable')
            path=s[np.argsort(np.arange(n)+z.normal(0,0.015*n,n),kind='stable')]
        pos=np.arange(n)
        radius={'full':n,'wide':round(.35*n),'medium':round(.24*n),'narrow':max(1,int(.009*n))}[wmode]
        lo=np.zeros(n,dtype=np.int64);hi=np.full(n,n-1,dtype=np.int64)
        if wmode!='full':
            lo[path]=np.maximum(0,pos-z.integers(max(1,radius//2),radius+1,n))
            hi[path]=np.minimum(n-1,pos+z.integers(max(1,radius//2),radius+1,n))
            if typ.startswith('medium') or typ.startswith('flat'):
                # ~40% average width; proactively set rather than tune from outcomes.
                lo[path]=np.maximum(0,pos-round(.23*n));hi[path]=np.minimum(n-1,pos+round(.23*n))
        E=set()
        if jmode=='chain':
            k=12
            lanes=z.integers(0,k,n)
            last={}
            for i,lane in enumerate(lanes):
                if lane in last:E.add((last[lane],i))
                last[lane]=i
        mgoal=min(5000,n*(n-1)//2,round(degree*n))
        while len(E)<mgoal:
            i,j=map(int,z.integers(0,n,2))
            if i!=j:E.add((min(i,j),max(i,j)))
        edges=[(int(path[i]),int(path[j])) for i,j in sorted(E)]
        z.shuffle(edges)
        data=np.column_stack([q,tok,fee,pout])
        fixed=L*int(fee.sum())+int(tok@pout)
        prod=np.outer(tok,fee)
        smith=fixed+int(np.tril(np.minimum(prod,prod.T),-1).sum())
        bill=fixed+int((np.cumsum(tok[path])-tok[path])@fee[path])
        B=max(bill,round(bill*(1+reserve)))
        d={'reward':rmode,'group':'V1'}
        if rmode=='exactcorr':
            g=z.integers(0,100001,(n,n),dtype=np.int32);r=(g//100).astype(np.int32)
        elif rmode=='zero':
            g=np.zeros((n,n),dtype=np.int32);r=np.zeros_like(g);q[:]=0;data[:,0]=0
        else:g,r=mod.matrices(d,data,path,z)
        np.fill_diagonal(g,0);np.fill_diagonal(r,0)
        body=mod.encode(n,L,B,data,g,r,edges,lo,hi)
        witness=(' '.join(str(i+1)for i in path)+'\n').encode()
        meta=dict(case=case,group='stress',slot=no,type=typ,n=n,m=len(edges),sha256=mod.digest(body),template=typ,
            reward=rmode,initial=L,budget=B,nominal=B,smith_cost=smith,witness_cost=bill,witness_sha256=mod.digest(witness),
            window_volume=int((hi-lo+1).sum()),complete_windows=int(((lo==0)&(hi==n-1)).sum()),role=role)
        yield body,witness,meta

def history(key,name,indices):
    wanted=set(indices)
    for case,slot,n,d in mod.schedule(bytes.fromhex(mod.SEEDS[key])):
        if int(case[1:]) not in wanted: continue
        b,w,m=mod.instance(bytes.fromhex(mod.SEEDS[key]),case,slot,n,d)
        m['case']=f'{name}-{case[1:]}';m['role']='historical-development'
        yield b,w,m

def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['dev','blind','historical','commit'])
    p.add_argument('--dest',type=Path)
    p.add_argument('--secret',type=Path,default=Path('/tmp/astra12_blind_seed.bin'))
    p.add_argument('--freeze',type=Path,action='append',help='freeze record(s); all candidates fixed before blind generation')
    args=p.parse_args()
    if args.mode=='commit':
        with args.secret.open('xb') as f:f.write(secrets.token_bytes(32))
        print("Seed commitment",mod.digest(args.secret.read_bytes()))
        return
    if not args.dest:p.error('--dest required')
    if args.mode=='dev':
        key=hashlib.sha256(b'Astra-12-public-development-2026-12-20').digest()
        cases=list(selected(key,'D1','V1',[1,2,3,4,5,7,11,12,13,15,20,24],'development'))
        cases+=list(selected(key,'D2','V2',[1,3,4,5,8,10,12,13,20,23,25],'development'))
        cases+=list(stress(key,'DS','development'))
        emit(args.dest,cases)
    elif args.mode=='historical':
        cases=list(history('I','HI',[1,2,3,5,7,12,20,25,32,40,54,67,70,75]))
        cases+=list(history('J','HJ',[1,2,3,5,7,12,20,25,32,40,54,67,70,75]))
        emit(args.dest,cases)
    else:
        if not args.freeze or not all(f.exists()for f in args.freeze):p.error('all candidate executable freeze records required before blind input generation')
        key=args.secret.read_bytes()
        freezes=[json.loads(f.read_text()) for f in args.freeze]
        for freeze in freezes:
            if not freeze.get('solvers') or 'candidate' not in freeze['solvers']:p.error('invalid freeze record')
            if mod.digest(key) not in freeze.get('seed_commitment',''):p.error('seed commitment mismatch')
            if mod.digest(Path(__file__).read_bytes()) != freeze['case_generation_sha']:p.error('generator changed after freeze')
            if mod.digest(OLD.read_bytes())!=freeze['original_generator_sha']:p.error('original generator changed')
            for f,h in freeze['binaries'].items():
                if mod.digest(Path(f).read_bytes())!=h:p.error('frozen binary changed')
            for f,h in freeze['sources'].items():
                if mod.digest(Path(f).read_bytes())!=h:p.error('frozen source changed')
        if len({(f['workers'],f['internal_time'],f['external_time'],tuple(f['fixed_seed_pair']))for f in freezes})!=1:p.error('all formal comparisons must share timings, seeds and concurrency')
        # This public generator plus precommitted hidden seed determine all cases.
        cases=list(selected(key,'B1','V1',list(range(1,26)),'blind-ordinary'))
        cases+=list(stress(key,'BS','blind-stress'))
        emit(args.dest,cases)
        (args.dest/'blind_seed_revealed.txt').write_text(key.hex()+'\n')
        (args.dest/'freezes.json').write_text(json.dumps(freezes,indent=2,ensure_ascii=False)+'\n')
        if len(freezes)==1:(args.dest/'freeze.json').write_text(json.dumps(freezes[0],indent=2,ensure_ascii=False)+'\n')
if __name__=='__main__':main()
