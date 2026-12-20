from pathlib import Path
import subprocess,json,csv,sys,resource,time
here=Path(__file__).resolve().parent
dat=here.parent
def limit():
    resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
def run(z,k,t,cases):
    out=here/z;out.mkdir(exist_ok=True);col='s n k initial best gain roots complete skip positive nodes leaves hits sec rss wall code'.split()
    with open(out/'scores.csv','w') as f:
        w=csv.DictWriter(f,col);w.writeheader()
        for s in cases:
            case='S03-'+s
            p=dat/'s03'/f'{case}.in'
            a=dat/'bench/dev/r1'/f'{case}.fused.out'
            q=time.perf_counter()
            with open(p,'rb') as src:
                r=subprocess.run([str(here/sys.argv[1]),str(a),k,str(4*10**7),t,'1000000'],stdin=src,capture_output=True,preexec_fn=limit,timeout=15)
            dt=time.perf_counter()-q
            (out/(case+'.out')).write_bytes(r.stdout)
            (out/(case+'.err')).write_bytes(r.stderr)
            info=json.loads(r.stderr) if not r.returncode else {'best':0}
            info.update(s=s,wall=dt,code=r.returncode)
            w.writerow(info);f.flush()
            print(info,flush=True)
if __name__=='__main__':
    run(*sys.argv[2:5],sys.argv[5:])
