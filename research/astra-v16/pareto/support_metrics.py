"""Exact rational post-processing of the support oracle's integer data."""
from fractions import Fraction
def certificate(line,denominator=None):
    val=lambda n: n if n=='inf' else int(n)
    v={k:val(x) for k,x in [a.split('=') for a in line.split()] if k!='sec'}
    K,u,b,x,j=v['K'],v['u'],v['v'],v['x'],v['j']
    h=K*b
    assert u>0 and K>0 and b>=0 and u*v['supportLow']<=h<=u*v['supportHigh']
    assert u*x-b*j==v['first']
    if h==0:
        assert x==0 and v['supportHigh']==0
        return 'zero', Fraction(0)
    assert x>0
    m=min(h,u*x)
    d=(u*x-h)**2
    width=v['secondGap']
    if d==0:return 'fixed',Fraction(0)
    if v['allNear']:return 'lattice',Fraction(0)
    if v['tieExact'] and (width=='inf' or d<=2*m*width):return 'second',Fraction(0)
    # If we know the best among supported ties, every strictly better
    # solution pays at least the second-best scalar deficit.
    penalty=width if v['tieExact'] and width!='inf' else 0
    r=Fraction(d-2*m*penalty,2*h*m)
    cap=min(Fraction(100),100*r)
    if denominator is not None and r<1:
        # exp(t) >= sum_{i=0}^{24} t^i / i! for t >= 0
        t=Fraction(j,K)
        step=series=Fraction(1)
        for i in range(1,25):
            step*=t/i
            series+=step
        a=Fraction(100*x,denominator)/series
        cap=min(cap,a*r/(1-r))
    # Serialize a rational rounded upward to 1e-16.
    cap=Fraction(-(-cap.numerator*10**16//cap.denominator),10**16)
    return 'bound',cap
