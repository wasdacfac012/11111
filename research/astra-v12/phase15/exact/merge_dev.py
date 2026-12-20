from dev import here,dat,limit
import csv,subprocess,json,re,time,sys
def sc(p,f):
    r=subprocess.run([here.parents[1]/'phase13/bin/scorer',p,f],capture_output=True,text=True)
    text=r.stdout+r.stderr
    if 'valid: yes' not in text:return 0
    return float(re.search('points: ([0-9.]+)',text)[1])
def run(exe,z,t,tries):
    out=here/z;out.mkdir(exist_ok=True)
    with(open(out/'scores.csv','w'))as f:
        w=csv.DictWriter(f,'s seed n init best rounds stages checked merges smaller bigger candidates accepted sec rss ref wall code valid score gain'.split());w.writeheader()
        for s in '01 08 11 14 21 24'.split():
            case='S03-'+s
            p=dat/'s03'/f'{case}.in'
            a=dat/'bench/dev/r1'/f'{case}.fused.out'
            ref=sc(p,a)
            for seed in ['cold','anchor']:
                u=out/(case+'_'+seed+'.out')
                start=time.perf_counter()
                with open(p,'rb')as src:
                    try:r=subprocess.run([here/exe,'-'if seed=='cold'else a,t,tries],stdin=src,capture_output=True,preexec_fn=limit,timeout=4.30)
                    except subprocess.TimeoutExpired as e:r=subprocess.CompletedProcess([],124,e.stdout or b'',e.stderr or b'')
                dt=time.perf_counter()-start
                u.write_bytes(r.stdout);u.with_suffix('.err').write_bytes(r.stderr)
                data=json.loads(r.stderr)if not r.returncode else {}
                score=0 if r.returncode else sc(p,u);valid=score>0
                if valid:assert abs(score-data['best'])<1e-8
                data.update(s=s,seed=seed,ref=ref,wall=dt,code=r.returncode,valid=valid,score=score,gain=score-ref)
                w.writerow(data);f.flush()
                print(s,seed,data['gain'],round(dt,3),valid,flush=True)
if __name__=='__main__':run(*sys.argv[1:])
