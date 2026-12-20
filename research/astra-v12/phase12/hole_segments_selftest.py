#!/usr/bin/env python3
"""Independent full-route enumeration for fixed non-adjacent hole neighborhoods."""
from benchmark import *
from small_exact import encode
from random import Random
from itertools import permutations
from collections import Counter

def make(seed,n,kind):
    z=Random(seed);w=list(range(n));z.shuffle(w);rank={j:i for i,j in enumerate(w)}
    initial=z.randrange(1,200001)
    q=[z.randrange(100001) for _ in w]
    pin=[z.randrange(1,10001) for _ in w]
    o=[z.randrange(50001) for _ in w]
    po=[z.randrange(1,10001) for _ in w]
    if kind==5:o=[3*x for x in pin]
    gain=[[0 if i==j else z.randrange(100001) for j in w]for i in w]
    risk=[[0 if i==j else gain[i][j]//100 if kind==6 else z.randrange(1001)for j in w]for i in w]
    e=[]
    if kind in (1,2,3,4):
      p={1:.08,2:.35,3:.15,4:.45}[kind]
      e=[(a,b)for a in w for b in w if rank[a]<rank[b] and z.random()<p]
    if kind in (1,2,3,4):
      width={1:n//2,2:n//3,3:2,4:1}[kind]
      windows=[(max(0,rank[j]-z.randrange(width+1)),min(n-1,rank[j]+z.randrange(width+1)))for j in range(n)]
    else:windows=[(0,n-1)]*n
    C0=initial*sum(pin)+sum(a*b for a,b in zip(o,po))
    bill=C0+sum(o[a]*pin[b]for t,a in enumerate(w)for b in w[t+1:])
    B=bill if kind in(5,7) else bill+z.randrange(max(1,bill//5))
    h=[]
    candidates=list(range(n));z.shuffle(candidates)
    for t in candidates:
       if len(h)<min(7,max(2,n//2)):h.append(t)
    h.sort()
    # Mix tiny, moderately large, and arbitrary separated holes.
    if seed%3==0 and len(h)>2:
       h=sorted(z.sample(h,z.randrange(2,len(h)+1)))
    return Problem(n,initial,B,q,o,pin,po,gain,risk,e,windows),w,h

def oracle(p,w,h):
    var=[w[t] for t in h];count=0;best=None
    for perm in permutations(var):
      path=w[:]
      for t,j in zip(h,perm):path[t]=j
      try:
         ev=score_order(p,path,exact=True)
      except ValueError:continue
      count+=1
      if best is None or ev['score']>best['score']:best=ev
    return count,best

def main():
    dest=BASE/'hole_segments_selftest';dest.mkdir(exist_ok=True)
    (dest/'inputs').mkdir(exist_ok=True);(dest/'seed_witnesses').mkdir(exist_ok=True)
    rows=[];total_perm=0;total_legal=0
    for i in range(192):
       n=6+i%9;kind=i%8
       p,w,h=make(20261220300+i,n,kind)
       fp=dest/'inputs'/f'HX{i:03}.in';fw=dest/'seed_witnesses'/f'HX{i:03}.out';out=dest/f'HX{i:03}.out';err=dest/f'HX{i:03}.err'
       fp.write_bytes(encode(p));fw.write_text(' '.join(str(j+1)for j in w)+'\n')
       legal,best=oracle(p,w,h);assert legal>0
       stats=limited_run([str(BASE/'bin'/'holes_segments'),str(fw),'2.0','15076213','--fixed-holes']+[str(t+1)for t in h],fp,str(out),str(err),4.30,max(os.sched_getaffinity(0)))
       assert stats['status']=='OK',(i,stats,err.read_text())
       stats.update(validator(fp,out,str(BASE/'bin'/'scorer')))
       assert stats['status']=='OK',(i,stats)
       ev=score_order(p,parse_output(out),True)
       assert ev['score']==best['score'],(i,h,ev,best,err.read_text())
       data=json.loads(err.read_text());assert data['fixed_hole_certified'],(i,data)
       total_perm+=math.factorial(len(h));total_legal+=legal
       rows.append(dict(case=i,n=n,k=len(h),kind=kind,holes=' '.join(str(t+1)for t in h),all_perms=math.factorial(len(h)),legal=legal,optimal_score=str(best['score']),**stats,**data))
    save_csv(dest/'runs.csv',rows)
    print('PASS',len(rows),'all hole permutations',total_perm,'budget-window-precedence valid',total_legal,'certified',sum(r['fixed_hole_certified']for r in rows),'peakRSS',max(r['rss_kib']for r in rows))
if __name__=='__main__':main()
