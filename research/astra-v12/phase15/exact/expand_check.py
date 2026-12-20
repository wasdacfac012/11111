import itertools,csv,sys,decimal,pathlib,json,subprocess,time,resource
from dev import here,limit
D=decimal.Decimal
decimal.getcontext().prec=70
src=here.parents[1]/'phase12/small_exact'
def check(item,solver):
    t=item['case'];p=src/'inputs'/(t+'.in')
    lines=p.read_text().splitlines();n,L,B=map(int,lines[0].split());r=range(n)
    d=lambda s:int(D(s)*1000)
    Q,o,f,pout=zip(*[(d(a),int(b),int(c),int(dd))for a,b,c,dd in (x.split() for x in lines[1:1+n])])
    q=sum(Q);fixed=L*sum(f)+sum(a*b for a,b in zip(o,pout))
    g,z=([list(map(d,x.split()))for x in lines[a:a+n]]for a in (n+1,2*n+1))
    m=int(lines[3*n+1]);ps=[tuple(int(a)-1 for a in l.split())for l in lines[3*n+2:]];E,W=ps[:m],ps[m:]
    good={}
    for x in itertools.permutations(r):
        if any(t<W[i][0] or t>W[i][1]for t,i in enumerate(x)):continue
        if any(x.index(i)>x.index(j)for i,j in E):continue
        c=fixed;out=0
        for i in x:c+=out*f[i];out+=o[i]
        if c>B:continue
        G=sum(g[i][j]for i,j in zip(x,x[1:]));R=sum(z[i][j]for i,j in zip(x,x[1:]))
        good[x]=D(100)*(q+G)/(q+100000*(n-1))*(-D(c)/B-D(R)/500000).exp()
    assert len(good)==int(item['valid'])
    first=min(good,key=good.get)
    anchor=here/'_test.out'
    anchor.write_text(' '.join(str(i+1) for i in first)+'\n')
    for s,k in sorted(set([(0,n),(1 if n>2 else 0,max(2,n-2)),(0,max(2,n-1))])):
        best=max(v for x,v in good.items()if x[:s]==first[:s]and x[s+k:]==first[s+k:])
        for mu in [1000000,14000000]:
            proc=subprocess.run([str(here/solver),str(anchor),str(k),str(1<<22),'3.5',str(mu),str(s),str(max(2,k-2)),str(n%3)],input=p.read_bytes(),capture_output=True,preexec_fn=limit,timeout=4.3)
            assert proc.returncode==0,(t,proc.stderr)
            sl,answer=proc.stderr.decode().splitlines(); cuts=list(map(int,sl.split()))
            worlds=[first[a:b]for a,b in zip(cuts,cuts[1:])]
            best=max(good[path] for route in itertools.permutations(worlds) if (path:=first[:s]+sum(route,())+first[s+k:]) in good)
            st=json.loads(answer)
            res=tuple(int(a)-1 for a in proc.stdout.split())
            assert res[:s]==first[:s] and res[s+k:]==first[s+k:]
            assert good[res]==best,(t,k,s,mu,st,best,good[res])
            assert st['complete']+st['skip']==1
            yield [t,n,s,k,mu,best,good[res],len(good),st['nodes'],st['leaves'],st['sec']]
    anchor.unlink()
def main():
    solver=sys.argv[1];cases=steps=nodes=leaves=legal=0
    with (here/(solver+'_check.csv')).open('w')as f:
        w=csv.writer(f);w.writerow('case n s k mu best score legal nodes leaves sec'.split())
        for r in csv.DictReader((src/'results.csv').open()):
            for row in check(r,solver):
                w.writerow(row);steps+=1;nodes+=row[8];leaves+=row[9];f.flush()
            cases+=1;legal+=int(r['valid'])
    print('OK cases,valid,trials,nodes,leaves',cases,legal,steps,nodes,leaves)
if __name__=='__main__':main()
