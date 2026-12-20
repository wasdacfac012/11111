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
    possible=set()
    for bits in range(1<<n):
        order=tuple(first[i]for side in [0,1] for i in range(n)if (bits>>i)&1==side)
        if order in good:possible.add(order)
    best=max(good[o]for o in possible)
    for reverse in (0,1):
        for labels in (0,1):
            proc=subprocess.run([here/solver,anchor,str(labels),'3.7','1','1',str(reverse)],input=p.read_bytes(),capture_output=True,preexec_fn=limit,timeout=4.3)
            assert proc.returncode==0,(t,proc.stderr)
            st=json.loads(proc.stderr);res=tuple(int(a)-1 for a in proc.stdout.split())
            assert res in possible and good[res]>=good[first]
            if not labels:
                assert good[res]==best,(t,reverse,st,best,good[res])
                assert st['leaves']>=len(possible)-1
            assert st['sweeps']==1 and st['open']==0
            yield [t,n,reverse,labels,len(possible),best,good[res],len(good),st['nodes'],st['leaves'],st['sec']]
    anchor.unlink()
def main():
    solver=sys.argv[1];cases=steps=nodes=leaves=legal=0
    with (here/(solver+'_check.csv')).open('w')as f:
        w=csv.writer(f);w.writerow('case n reverse labels possible best score legal nodes leaves sec'.split())
        for r in csv.DictReader((src/'results.csv').open()):
            for row in check(r,solver):
                w.writerow(row);steps+=1;nodes+=row[8];leaves+=row[9];f.flush()
            cases+=1;legal+=int(r['valid'])
    print('OK cases,valid,trials,nodes,leaves',cases,legal,steps,nodes,leaves)
if __name__=='__main__':main()
