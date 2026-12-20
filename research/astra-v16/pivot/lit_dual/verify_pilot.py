from pathlib import Path
import tempfile,subprocess,sys,itertools,random,math
g=random.Random(3219)
orders=feas=hidden=improves=0
with tempfile.TemporaryDirectory() as directory:
 anchor=Path(directory)/'a.out'
 for k in range(70):
    n=6+k%7;q=list(range(n))
    w=[g.randint(1,30)for _ in q];p=[g.randint(1,30)for _ in q]
    E=[(i,j)for i,j in itertools.combinations(q,2) if g.random()<.06]
    L=[0 if not k%4 else g.randrange(i+1)for i in q]
    H=[n-1 if not k%4 else g.randrange(i,n)for i in q]
    G=[[g.randrange(101)for _ in q]for _ in q];R=[[g.randrange(2)for _ in q]for _ in q]
    fixed=sum(w)+sum(p)
    def bill(v):return fixed+sum(w[x]*p[y]for x,y in itertools.combinations(v,2))
    B=bill(q)+g.randrange(3000)
    def value(v):
       if any(v.index(a)>v.index(b)for a,b in E)or any(not L[x]<=i<=H[x]for i,x in enumerate(v))or bill(v)>B:return -1.
       return 100*(50*n+sum(G[x][y]for x,y in zip(v,v[1:])))/(50*n+100*(n-1))*math.exp(-bill(v)/B-sum(R[x][y]for x,y in zip(v,v[1:]))/500)
    s=best=value(q);counts=[0,0,0]
    anchor.write_text(' '.join(str(x+1)for x in q)+'\n')
    data=[f'{n} 1 {B}']+[f'50 {w[x]} {p[x]} 1'for x in q]+[' '.join(map(str,row))for row in G+R]+[str(len(E))]+[f'{a+1} {b+1}'for a,b in E+list(zip(L,H))]
    for six in itertools.combinations(range(n+1),6):
       for mode in (0,1):
          if mode:a,b,d,e,f,c=six
          else:a,d,e,f,b,c=six
          orders+=1
          outer=q[:a]+q[b:c]+q[a:b]+q[c:]
          v=q[:d]+q[e:f]+q[d:e]+q[f:];ans=value(v[:a]+v[b:c]+v[a:b]+v[c:])
          if ans<0:continue
          best=max(best,ans);counts[0]+=1;counts[1]+=value(outer)<0 and value(v)<0;counts[2]+=ans>s+1e-11
    o=subprocess.run([sys.argv[1],anchor,'32'],input='\n'.join(data)+'\n',text=True,capture_output=True,check=True)
    z=o.stderr.strip().split(',')
    assert counts==list(map(int,z[11:14])),(k,counts,z)
    assert abs(best-s-float(z[14]))<1e-8 and float(z[6])+s+1e-8>=best
    assert abs(value([int(x)-1 for x in o.stdout.split()])-best)<1e-8
    feas+=counts[0];hidden+=counts[1];improves+=counts[2]
print('cases pairs valid both_invalid increases')
print(70,orders,feas,hidden,improves)
