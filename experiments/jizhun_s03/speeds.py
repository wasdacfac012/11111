"""Compare times for equal work, never used to choose scores."""
import csv,sys,statistics,collections
from pathlib import Path as P
root=P(__file__).resolve().parent
families=dict(open=[1,8,11,14,21,24],flat=[2,7,10,15,19],chains=[3,6,13,17,23],band=[4,9,16,20,25],scarce=[5,12,18,22])
family={i:f for f,ids in families.items()for i in ids}
def table(name,details=False):
    rows=list(csv.DictReader((root/f'speed_{name}.csv').open()))
    cases=collections.defaultdict(list)
    for r in rows:
        assert int(r['match'])==1
        cases[int(r['case'][-2:])].append(r)
    groups=collections.defaultdict(list)
    for i,rl in sorted(cases.items()):
        if not [k for k in rl if k['version']=='original']:continue
        a,b=sorted(rl,key=lambda r:r['version']!='original')
        assert all(a[k]==b[k] for k in 'clocks rng moves passes cpu'.split())
        if i==20:continue
        old,new=float(a['seconds']),float(b['seconds'])
        groups[family[i]].append((a,b))
        if details:print('%02d %-6s %.3f -> %.3f s  %5.2fx'%(i,family[i],old,new,old/new))
    groups['all']=sum(list(groups.values()),[])
    def speed(pairs,k):
        a,b=map(lambda rr:sum(float(r[k])for r in rr),zip(*pairs))
        return '-' if a<0.001 or b<=0 else f'{a/b:.3f}x'
    print(name,' '.join(f'{g}({len(e)})={speed(e,"seconds")}'for g,e in groups.items()))
    if details:print('  '+' '.join(f'{v}={speed(groups["all"],v)}'for v in 'init ranking anneal chase frontier band network interleave'.split()))
if __name__=='__main__':
    names=sys.argv[1:]
    for name in names:table(name,len(names)==1)
