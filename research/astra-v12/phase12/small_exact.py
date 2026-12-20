#!/usr/bin/env python3
"""Independent exhaustive oracle; no output is supplied to candidates."""
from benchmark import *
from random import Random
from itertools import permutations
def mk(seed):
    z=Random(seed);n=2+seed%7
    L=z.randrange(1,200001)
    q=[z.randrange(100001)for _ in range(n)]
    o=[z.choice([0,1,z.randrange(50001)])if seed%4==0 else z.randrange(50001) for _ in range(n)]
    pin=[z.randrange(1,10001)for _ in range(n)]
    pout=[z.randrange(1,10001)for _ in range(n)]
    if seed%7==0:o=[4*x for x in pin]
    gain=[[0 if i==j else z.randrange(100001) for j in range(n)]for i in range(n)]
    risk=[[0 if i==j else gain[i][j]//100 if seed%3==0 else z.randrange(1001) for j in range(n)]for i in range(n)]
    path=z.sample(range(n),n)
    pos={x:t for t,x in enumerate(path)}
    deg=[0,.16,.48][seed%3]
    ed=[(i,j)for i in range(n)for j in range(n)if pos[i]<pos[j] and z.random()<deg]
    w=[(z.randrange(pos[i]+1),z.randrange(pos[i],n)) if seed%3 else (0,n-1) for i in range(n)]
    base=L*sum(pin)+sum(a*b for a,b in zip(o,pout))
    bc=base+sum(o[a]*pin[b]for k,a in enumerate(path)for b in path[k+1:])
    B=bc+[0,z.randrange(1,10**8),10**12][seed%3]
    return Problem(n,L,B,q,o,pin,pout,gain,risk,ed,w),path
def fmt(v):return f"{v//1000}.{v%1000:03}"
def encode(p):
    lines=[f'{p.n} {p.initial} {p.budget}']
    for q,o,c,f in zip(p.quality,p.out,p.pin,p.pout):lines.append(f'{fmt(q)} {o} {c} {f}')
    for a in p.gain+p.risk:lines.append(' '.join(map(fmt,a)))
    lines += [str(len(p.edges))]+[f'{i+1} {j+1}'for i,j in p.edges]+[f'{l+1} {h+1}'for l,h in p.win]
    return ('\n'.join(lines)+'\n').encode()
def exact(p):
    count=0;best=None;bestp=None
    fixed=p.initial*sum(p.pin)+sum(a*b for a,b in zip(p.out,p.pout))
    for seq in permutations(range(p.n)):
        pos={i:t for t,i in enumerate(seq)}
        if any(not p.win[i][0]<=t<=p.win[i][1]for t,i in enumerate(seq)):continue
        if any(pos[a]>=pos[b]for a,b in p.edges):continue
        C=fixed+sum(p.out[a]*p.pin[b]for k,a in enumerate(seq)for b in seq[k+1:])
        if C>p.budget:continue
        ev=score_order(p,seq,exact=True)
        assert ev['cost']==C
        count+=1
        if best is None or ev['score']>best['score']:best,bestp=ev,seq
    assert count
    return best,bestp,count
def main():
    a=argparse.ArgumentParser()
    a.add_argument('--cases',type=int,default=112)
    a.add_argument('--dest',type=Path,default=BASE/'small_exact')
    a.add_argument('--candidate')
    a.add_argument('--internal',type=float,default=.8)
    a=a.parse_args()
    if a.dest.exists():raise FileExistsError(a.dest)
    (a.dest/'inputs').mkdir(parents=True)
    (a.dest/'optima').mkdir()
    rows=[];count_perm=count_valid=0
    for k in range(a.cases):
        p,w=mk(1000081+k);path=a.dest/'inputs'/f'E{k:03}.in'
        path.write_bytes(encode(p));assert read_problem(str(path))==p
        best,seq,v=exact(p);count_perm+=math.factorial(p.n);count_valid+=v
        opt=a.dest/'optima'/f'E{k:03}.out';opt.write_text(' '.join(str(x+1)for x in seq)+'\n')
        audit=validator(path,opt,str(BASE/'bin'/'scorer'));assert audit['status']=='OK',(k,audit)
        assert abs(audit['score']-float(best['score']))<5.1e-11
        row=dict(case=f'E{k:03}',n=p.n,valid=v,opt_score=str(best['score']),cost=best['cost'],gain=best['gain_milli'],risk=best['risk_milli'],sha256=sha(path))
        if a.candidate:
            cmd=shlex.split(a.candidate);cmd[0]=executable_path(cmd[0])
            out=a.dest/f'E{k:03}.candidate.out';err=a.dest/f'E{k:03}.candidate.err'
            stats=limited_run(fmt_cmd(cmd,a.internal,SEEDS[0]),path,str(out),str(err),4.30,min(os.sched_getaffinity(0)))
            if stats['status']=='OK':stats.update(validator(path,out,str(BASE/'bin'/'scorer')))
            row.update(candidate_status=stats['status'],candidate_score=stats['score'],gap=float(best['score'])-stats['score'])
        rows.append(row)
        if (k+1)%14==0:print(k+1,count_perm,count_valid,flush=True)
    save_csv(a.dest/'results.csv',rows)
    print('PASS',len(rows),count_perm,count_valid)
if __name__=='__main__':main()
