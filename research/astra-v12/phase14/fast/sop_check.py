#!/usr/bin/env python3
"""Independent exhaustive paired-neighborhood verification; synthetic and historical development only."""
import sys,itertools,random,tempfile,subprocess,math,csv,time,re
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'phase13'))
from benchmark import Problem,read_problem,score_order,parse_output
ROOT=Path(__file__).resolve().parents[2]
def make(rng,n,k):
    p=list(range(n)); rng.shuffle(p); at={i:t for t,i in enumerate(p)}
    q=[rng.randrange(10000,100000) for _ in p]; o=[rng.randrange(100,2000)for _ in p];f=[rng.randrange(100,2000)for _ in p];post=[rng.randrange(100,2000)for _ in p]
    if k%5==0: f=[1000]*n;o=[1000]*n
    E=[(a,b) for a in p for b in p if at[a]<at[b] and rng.random()<(0 if k%3==0 else .08)]
    W=[(0,n-1) if k%4==0 else (rng.randint(0,at[i]),rng.randint(at[i],n-1)) for i in range(n)]
    G=[[rng.randrange(0,100000) for j in p] for i in p];R=[[rng.randrange(0,70000) for j in p]for i in p]
    initial=rng.randrange(100,1000); C=0;h=initial
    for i in p:C+=h*f[i]+o[i]*post[i];h+=o[i]
    B=C+rng.randrange(0,max(1,C//5)) if k%2==0 else C
    return Problem(n,initial,B,q,o,f,post,G,R,E,W),p
def write_prob(path,p):
    def milli(x):return f'{x//1000}.{x%1000:03d}'
    with path.open('w') as f:
        print(p.n,p.initial,p.budget,file=f)
        for i in range(p.n):print(milli(p.quality[i]),p.out[i],p.pin[i],p.pout[i],file=f)
        for a in p.gain+p.risk:print(*(milli(x)for x in a),file=f)
        print(len(p.edges),file=f)
        for a,b in p.edges:print(a+1,b+1,file=f)
        for a,b in p.win:print(a+1,b+1,file=f)
def brute(p,seq):
    def ev(v):
        try:return score_order(p,v)['score']
        except ValueError:return 0.
    def move(s,l,m,r):return s[:l]+s[m:r]+s[l:m]+s[r:]
    base=single=best=ev(seq);moves=[]
    # Enumerate all geometric moves, even individually budget-infeasible.
    for l,m,r in itertools.combinations(range(p.n+1),3):
        t=move(seq,l,m,r);at={i:j for j,i in enumerate(t)}
        if any(not p.win[i][0]<=j<=p.win[i][1]for j,i in enumerate(t)) or any(at[a]>=at[b]for a,b in p.edges):continue
        z=ev(t);single=max(single,z);moves.append((l,m,r,t))
    best=single
    for l,m,r,t in moves:
        for L,M,R,_ in moves:
            if r<L:best=max(best,ev(move(t,L,M,R)))
    return base,single,best,len(moves)
def run(exe,problem,witness,out):
    t=time.monotonic()
    with open(problem,'rb')as f,open(out,'wb')as z:
        r=subprocess.run([exe,str(witness)],stdin=f,stdout=z,stderr=subprocess.PIPE,timeout=15)
    if r.returncode:raise ValueError(r.stderr.decode())
    words=r.stderr.decode().split(); d=dict(zip(words[::2],words[1::2]));d['wall']=time.monotonic()-t
    return d
def main():
    exe=sys.argv[1]; rng=random.Random(140314);pairwins=0;pair_only=0;allok=0
    with tempfile.TemporaryDirectory()as w:
        w=Path(w);fn=w/'p.in';wi=w/'p.w';out=w/'p.out'
        rows=[]
        for k in range(200):
            p,seq=make(rng,rng.randrange(5,11),k);write_prob(fn,p);wi.write_text(' '.join(str(i+1)for i in seq))
            a,b,c,ns=brute(p,seq);d=run(exe,fn,wi,out);got=score_order(p,parse_output(out))['score']
            assert abs(got-c)<1e-9 and abs(float(d['single'])-b)<1e-9 and int(d['swaps'])==ns and d['cap']=='0',(k,a,b,c,got,d)
            allok+=1;pairwins+=c>b+1e-9;pair_only+=c>b+1e-9 and abs(b-a)<1e-9
            rows.append([k,p.n,a,b,c,got,d['swaps'],d['filtered'],d['nodes'],d['kind']])
        print('synthetic checked',allok,'pair wins',pairwins,'pair-only',pair_only)
        with (ROOT/'phase14/fast/sop_small.csv').open('w')as f:
            cw=csv.writer(f);cw.writerow('case n start single best found legal_moves filtered nodes kind'.split());cw.writerows(rows)
        rows=[]
        for case in ('D1-01','D1-03','D1-05','D1-12','DS-04','DS-06','DS-08'):
            fn=ROOT/'phase12/dev/inputs'/f'{case}.in';wi=ROOT/'phase13/v47_vs_mixed_dev/r1'/f'{case}.baseline.out'
            p=read_problem(str(fn));d=run(exe,fn,wi,out)
            start=score_order(p,parse_output(wi))['score'];got=score_order(p,parse_output(out))['score']
            assert abs(got-float(d['best']))<1e-9 and abs(start-float(d['original']))<1e-9
            rows.append(dict(case=case,n=p.n,start=start,single=float(d['single']),best=got,delta=got-start,**{k:d[k]for k in ('kind','swaps','filtered','nodes','queries','cap','sec','wall')}))
            print(rows[-1])
        with (ROOT/'phase14/fast/sop_dev.csv').open('w')as f:
            cw=csv.DictWriter(f,fieldnames=rows[0].keys());cw.writeheader();cw.writerows(rows)
if __name__=='__main__':main()
