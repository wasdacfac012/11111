from random import Random
gen=Random(786929)
tests=positive=equal=strict=updates=0
for n in range(1,9):
 for t in range(512):
    a=[[gen.randrange(1,7) if gen.randrange(100)<t%97 else 0 for _ in range(n)] for _ in range(n)]
    m2=m3=1
    for row in a:
        r=sum(row)
        z=sum(v*v for v in row)
        s=sum(v*v*v for v in row)
        p2=r*r+3*z
        p3=r**3+3*r*z+4*s
        assert p3*p3<=p2**3
        m2*=p2
        m3*=p3
        for b in row:
            rr=r-b
            zz=z-b*b
            ss=s-b**3
            assert rr**3+3*rr*zz+4*ss+3*(rr*rr+zz)*b+6*rr*b*b+8*b**3==p3
            updates+=1
    d=[1]+[0]*((1<<n)-1)
    for mask in range(1,1<<n):
        i=mask.bit_count()-1
        d[mask]=sum(a[i][j]*d[mask^(1<<j)] for j in range(n) if (mask>>j)&1)
    assert ((1<<n)*d[-1])**3<=m3
    tests+=1
    positive+=d[-1]>0
    equal+=d[-1]>0 and ((1<<n)*d[-1])**3==m3
    strict+=m3*m3<m2**3
print('PASS seed 786929 n=1..8 cases',tests,'positive',positive,'positive_equal',equal,'strictly_tighter',strict,'column_forms',updates)
