#!/usr/bin/env python3
"""Reproduce frozen prefix BnB findings without altering solver or benchmark sources."""
import argparse, json, subprocess
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

UNSUPPORTED = """4 1 10000
100 0 100 1
0 36 1 1
0 34 1 1
0 0 1 1
0 0 0 0
50 0 0 0
100 0 0 0
0 0 0 0
0 0 0 0
0 0 0 0
0 0 0 0
0 0 0 0
3
2 3
1 4
3 4
1 4
1 4
1 4
1 4
"""
def round_case(cap):
    return f"""2 1 {cap}
100 50000 1 1
100 0 10000 1
0 100
99.999 0
0 0
0 0
0
1 2
1 2
"""

def log_bounds(a,b,terms=3):
    assert a>=b>0
    t=Fraction(a-b,a+b); power=t; y=0
    for k in range(terms):
        y+=2*power/(2*k+1); power*=t*t
    return y, y+2*power/((2*terms+1)*(1-t*t))

def execute(bin, inp, warm=None, fit=0, eta=1):
    with TemporaryDirectory() as tmp:
        w=Path(tmp)/'warm.out'
        if warm is not None: w.write_text(warm+"\n")
        r=subprocess.run([bin,str(w) if warm is not None else 'none','2','bnb',str(fit),'0',str(eta),'1'],
                         input=inp,text=True,capture_output=True,check=True,timeout=3)
        d=dict(t.split('=') for t in (['']+r.stderr.strip().splitlines())[-1].split() if '=' in t)
        d.pop('seconds',None)
        return r.stdout.strip(),d

def test_exponential(src):
    code=src.read_text()
    start=code.index('I up(I a,I b)')
    end=code.index('\nI64 ub(L H,L val)',start)
    body=code[start:end]
    harness=r'''#include <bits/stdc++.h>
using namespace std;
using I=__int128_t;
using I64=long long;
constexpr I64 Perfect=1000000000000LL;
void ensure(bool b,const char* reason){if(!b)throw runtime_error(reason);}
I parse(const string&s){I x=0;for(char c:s)if(c!='-')x=x*10+(c-'0');return s[0]=='-'?-x:x;}
''' + body + r'''
int main(){
    long long z,n;string a,b;
    while(cin>>z>>n>>a>>b){try{
        auto x=exponential(z,n,parse(a),parse(b));
        cout<<x.lo<<" "<<x.hi<<"\n";
    }catch(const exception&e){cout<<"exception\n";}}
}
'''
    vec=[]
    bd=[1, 10, 1234567890, 999000000000000000, 500000000000000000000]
    for b in bd:
        for k in [-64,-63,-32,-1,0,1,20,31,32]:
            for d in [-1,0,1]:
                for z,n in [(1,99900000),(1,1),(99900000,99900000),(99900000-1,99900000)]:
                    vec.append((z,n,k*b+d,b))
    rng=Random(31844)
    for i in range(1000):
        b=rng.randint(1,500000000000000000000)
        n=rng.randint(1,99900000)
        vec.append((rng.randint(1,n),n,rng.randint(-70*b,36*b),b))
    with TemporaryDirectory() as tmp:
        p=Path(tmp)/'h.cpp'; p.write_text(harness)
        e=str(Path(tmp)/'h')
        subprocess.run(['g++','-std=c++17','-O2',str(p),'-o',e],check=True,timeout=30)
        r=subprocess.run([e],input=''.join(f'{z} {n} {a} {b}\n' for z,n,a,b in vec),
                         capture_output=True,text=True,check=True,timeout=5)
    lines=r.stdout.splitlines()
    assert len(lines)==len(vec)
    width_nonclamp=0
    coarse_one=0
    coarse_full=0
    with localcontext() as ctx:
        ctx.prec=100
        for (z,n,a,b),ln in zip(vec,lines):
            lo,hi=map(int,ln.split())
            v=min(Decimal(10**12),Decimal(10**12)*Decimal(z)/n*(Decimal(a)/b).exp())
            assert Decimal(lo)-Decimal('1e-85') <= v <= Decimal(hi)+Decimal('1e-85'),(z,n,a,b,ln,v)
            coarse_one+=int((lo,hi)==(0,1))
            coarse_full+=int((lo,hi)==(0,10**12))
            if (lo,hi)!=(0,10**12):
                width_nonclamp=max(width_nonclamp,hi-lo)
    return {"vectors":len(vec),"coarse_unit":coarse_one,"coarse_full":coarse_full,
            "max_width_except_full":width_nonclamp}

def main():
    p=argparse.ArgumentParser()
    p.add_argument('binary')
    p.add_argument('--source',type=Path)
    a=p.parse_args()
    unsupported=[]
    assert log_bounds(3,2)[0]>Fraction(36,100)
    assert log_bounds(4,3)[1]<Fraction(34,100)
    assert Fraction(3600,10000*50)>Fraction(3400,10000*50)
    for warm in (None,'1 2 3 4','2 1 3 4','2 3 1 4'):
        for fit,eta in ((0,1),(4,1),(3,4)):
            x,d=execute(a.binary,UNSUPPORTED,warm,fit,eta)
            assert d['closed']=='1' and x=='2 1 3 4'
            unsupported.append({"warm":warm,"fit":fit,"eta":eta,"out":x,**d})
    # Rigorous each-side sign comparison with extremely short exact rational enclosure.
    exact_lo,exact_hi=log_bounds(300000,299999)
    near=[]
    for cap,warm in ((149999749999861,None),(149999749999862,'2 1')):
        penalty=Fraction(500000000,cap)
        l=exact_lo-penalty; u=exact_hi-penalty
        assert l>0 or u<0
        w='1 2' if l>0 else '2 1'
        x,d=execute(a.binary,round_case(cap),warm)
        near.append({"cap":cap,"warm":warm,"true_winner":w,"out":x,"difference_lower":str(l),
                     "difference_upper":str(u),"lower_floating_preview":float(l),
                     "upper_floating_preview":float(u),**d})
    zero_cases=[("all-zero","2 1 2\n0 0 1 1\n0 0 1 1\n0 0\n0 0\n0 0\n0 0\n0\n1 2\n1 2\n",'1 2'),
                ("zero-warm","2 1 2\n0 0 1 1\n0 0 1 1\n0 0\n0.001 0\n0 0\n0 0\n0\n1 2\n1 2\n",'2 1'),
                ("singleton","1 1 1\n0 0 1 1\n0\n0\n0\n1 1\n",'1')]
    zeros=[]
    for name,inp,w in zero_cases:
        x,d=execute(a.binary,inp,None if name=="singleton" else '1 2')
        assert x==w
        zeros.append({"case":name,"out":x,**d})
    out={"unsupported":unsupported,"near_ties":near,"zero_cases":zeros}
    if a.source: out['exp']=test_exponential(a.source)
    print(json.dumps(out,indent=2))
if __name__=='__main__':
    main()
