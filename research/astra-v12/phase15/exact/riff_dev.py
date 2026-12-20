import time,subprocess,csv,json,re,sys
from dev import here,limit,dat
def run(exe,z,opt,t,mu,rounds,*cases):
    out=here/z;out.mkdir(exist_ok=True)
    col='s n initial best gain trials sweeps pruned nodes leaves hits open maxshift nchg maxparts sec rss wall code valid exact'.split()
    with (out/'scores.csv').open('w')as f:
        w=csv.DictWriter(f,col);w.writeheader()
        for s in cases:
            case='S03-'+s
            p=dat/'s03'/f'{case}.in'
            a=dat/'bench/dev/r1'/f'{case}.fused.out'
            q=time.perf_counter()
            data={'s':s}
            with open(p,'rb')as src:
                try:
                    r=subprocess.run([here/exe,a,opt,t,mu,rounds],stdin=src,capture_output=True,preexec_fn=limit,timeout=4.3)
                except subprocess.TimeoutExpired as e:
                    r=subprocess.CompletedProcess([],124,e.stdout or b'',e.stderr or b'')
            dt=time.perf_counter()-q
            (out/(case+'.out')).write_bytes(r.stdout);(out/(case+'.err')).write_bytes(r.stderr)
            if not r.returncode:data.update(json.loads(r.stderr))
            score=subprocess.run([here.parents[1]/'phase13/bin/scorer',p,out/(case+'.out')],capture_output=True,text=True)
            v=score.stdout+score.stderr
            valid='valid: yes' in v and not r.returncode
            best=float(re.search('points: ([0-9.]+)',v)[1])if valid else 0
            if valid:assert abs(best-data['best'])<1e-8
            data.update(wall=dt,code=r.returncode,valid=valid,exact=best)
            if not valid:
                init=subprocess.run([here.parents[1]/'phase13/bin/scorer',p,a],capture_output=True,text=True)
                initial=float(re.search('points: ([0-9.]+)',init.stdout+init.stderr)[1])
                data.update(initial=initial,best=0,gain=-initial)
            w.writerow(data);f.flush();print(s,valid,data['gain'],round(dt,3),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
