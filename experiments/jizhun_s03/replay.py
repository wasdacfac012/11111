"""Replay the baseline clock. In addition to the route, verify the RNG and move counters."""
from pathlib import Path as P
import sys, subprocess as sp, os, json, csv, concurrent.futures as cf, random, time, statistics
def instrument(src):
    text=P(src+'.cpp').read_text()
    def change(a,b):
        nonlocal text
        if text.count(a)!=1:raise RuntimeError((src,a,text.count(a)))
        text=text.replace(a,b)
    patch=P('replay.inc').read_text().replace('double sec()', 'double yy()')
    change('Xq yy(){return chrono::duration<Xq>(Clock::now()-start).count();}',patch)
    change('int main(){using namespace routing;','int main(int argc,char**argv){using namespace routing;trace87::init(argv[1],argc>2);trace87::begin=trace87::now();')
    change('if(zE.empty())zE=cY;', 'trace87::finish(argv[1],cM);if(zE.empty())zE=cY;')
    change('++db;++cL;', '++trace87::passes;++db;++cL;')
    for name in ['void apply(', 'void zr(']:
        j=text.index('{',text.index(name))+1
        text=text[:j]+'++trace87::moves;'+text[j:]
    for k,name in enumerate(['bool zs(', 'void yj(', 'void anneal(', 'void chase(', 'Seq zl(', 'void zJ(', 'void xE(', 'void zt(']):
        j=text.index('{',text.index(name))+1
        text=text[:j]+f'trace87::Wall watch_{k}({k});'+text[j:]
    out='tr_'+src+'.cpp'
    P(out).write_text(text)
    sp.run(['g++','-O2','-std=c++23',out,'-o','tr_'+src],check=True)
def replay(src,case,cpu,save,rec):
    folder=P('timing');folder.mkdir(exist_ok=True)
    out=folder/(case+'.out');meta=folder/(case+'.json');tape=folder/(case+'.bin')
    with P('inputs',case+'.in').open('rb')as f:
        p=sp.run(['taskset','-c',str(cpu),'./tr_'+src,str(tape)]+([] if rec else ['replay']),stdin=f,capture_output=True,timeout=40)
    if p.returncode:raise RuntimeError((src,case,p.returncode,p.stderr[-250:]))
    cols='seconds clocks rng moves passes init ranking anneal chase frontier band network interleave'.split()
    a=dict(zip(cols,p.stderr.decode().strip().split()))
    if rec:
        out.write_bytes(p.stdout);meta.write_text(json.dumps(a))
    b=json.loads(meta.read_text())
    same=(p.stdout==out.read_bytes() and all(a[k]==b[k]for k in cols[1:5]))
    if not same:raise ValueError((src,case,a,b))
    return dict(case=case,cpu=cpu,version=src,match=int(same),**a)
def main():
    srcs=sys.argv[1:]
    if srcs[0]=='build':
        for name in srcs[1:]:instrument(name)
        return
    rec=srcs==['capture']
    if rec:srcs=['original']
    tag=os.getenv('TAG',srcs[-1])
    cases=[os.getenv('GROUP','S03')+'-%02d'%int(i)for i in os.getenv('CASES','1,2,3,4,5,7,8,9,10,13,14,15,18,19,20,22,25').split(',')]
    def job(i):
        res=[]
        for j,c in enumerate(cases[i::6]):
            for exe in (srcs if (j+i)%2==0 else srcs[::-1]):
                res.append(replay(exe,c,i*2,tag,rec))
        return res
    with cf.ThreadPoolExecutor(6)as pool:
        rows=sum(pool.map(job,range(6)),[])
    with open('speed_'+tag+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for exe in srcs:
        print(exe,[(k,round(sum(float(r[k]) for r in rows if r['version']==exe),3))for k in ['seconds','init','ranking','anneal','chase','frontier','band','network','interleave']],flush=True)
if __name__=='__main__':main()
