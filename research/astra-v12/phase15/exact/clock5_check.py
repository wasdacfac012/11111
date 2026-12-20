from pathlib import Path
import sys,csv,itertools,subprocess,decimal,time,resource
D=decimal.Decimal
decimal.getcontext().prec=65
here=Path(__file__).resolve().parent
root=here.parents[1]
def dec(x):
    return int(1000*D(x))
def parse(path):
    lines=path.read_text().splitlines()
    n,L,B=map(int,lines[0].split()); v=range(n)
    tasks=[row.split() for row in lines[1:n+1]]
    q,o,f,h=zip(*[(dec(a),int(b),int(c),int(d)) for a,b,c,d in tasks])
    fixed=sum(f)*L+sum(i*j for i,j in zip(o,h))
    g,r=[ [list(map(dec,x.split())) for x in lines[n*c+1:n*(c+1)+1]] for c in (1,2)]
    m=int(lines[3*n+1])
    pairs=[tuple(int(z)-1 for z in row.split()) for row in lines[3*n+2:]]
    assert len(pairs)==m+n
    precedence=pairs[:m];windows=pairs[m:]
    for perm in itertools.permutations(v):
        if any(t<windows[i][0] or t>windows[i][1] for t,i in enumerate(perm)):continue
        if any(perm.index(i)>perm.index(j) for i,j in precedence):continue
        c=fixed;out=0
        for i in perm:
            c+=f[i]*out;out+=o[i]
        if c>B:continue
        G=sum(g[i][j] for i,j in zip(perm,perm[1:]));R=sum(r[i][j] for i,j in zip(perm,perm[1:]))
        yield G,R,c,B,sum(q)
def limit():
    resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
def check():
    out=here/'clock5_check.csv';src=root/'phase12/small_exact'
    weights=0;cases=0;routes=0
    with out.open('w') as f:
        w=csv.writer(f)
        w.writerow('case,n,perms,mu,H,LL,UB,score_opt,score_upper,time_s,rss_kib'.split(','))
        for e in csv.DictReader((src/'results.csv').open()):
            case=e['case']
            p=src/'inputs'/f'{case}.in'
            a=src/'optima'/f'{case}.out'
            feasible=list(parse(p))
            assert len(feasible)==int(e['valid'])
            cases+=1;routes+=len(feasible)
            for mu in [1000000,14000000]:
                r=subprocess.run([str(here/'clock5'),str(a),'7',str(mu),'35','2.0','6'],input=p.read_bytes(),capture_output=True,timeout=4.3,preexec_fn=limit)
                if r.returncode==3 and int(e['gain'])+feasible[0][4]==0: continue
                assert not r.returncode,(e,r.stderr)
                n,H,K,x,target,first,best,firstub,ub,iters,t,rss=r.stdout.decode().split()
                H=int(H); best=int(best)
                for g,R,c,B,Q in feasible:
                    assert (best*H*B*500000)>=10**10*(g*B*500000-R*H*B-c*H*500000),(case,mu,r.stdout)
                    weights+=1
                assert D(ub)>=D(e['opt_score'])
                w.writerow([case,n,len(feasible),x,H,target,best,e['opt_score'],ub,t,rss]);f.flush()
    print('OK',cases,routes,weights)
if __name__=='__main__':check()
