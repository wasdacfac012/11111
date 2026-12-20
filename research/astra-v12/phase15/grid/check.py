import sys,csv,subprocess as sp,math
from decimal import Decimal as D
sys.path.insert(0,'phase12')
from small_exact import mk,exact,encode
def test(k):
 p,_=mk(k)
 sol,perm,count=exact(p)
 r=sp.run(['phase15/bin/grid','-','10','5'],input=encode(p),capture_output=True)
 if r.returncode:print(k,r.stderr[-300:]);raise RuntimeError()
 n,w,H,val,z,t,rss=r.stdout.decode().split()
 opt=D(sol['score'])
 assert D(z)>=opt,(k,z,opt)
 return k,p.n,w,math.factorial(p.n),count,H,val,z,str(opt),t,rss
data=[test(5138590+k)for k in range(168)]
with open('phase15/grid/checked.csv','w')as f:
 w=csv.writer(f);w.writerow('seed n width permutations legal H dual upper optimum seconds rss'.split());w.writerows(data)
print(len(data),sum(r[3]for r in data),sum(r[4]for r in data))
