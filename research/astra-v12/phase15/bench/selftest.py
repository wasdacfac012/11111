"""Isolated disposable regression tests. Never use or expose the hidden seed."""
import tempfile,sys,subprocess,os,signal,csv,time
from pathlib import Path
sys.dont_write_bytecode=True
import harness as h
def main():
    os.chdir(h.ROOT);assert os.sched_getaffinity(0)=={6}
    h.check_commit()
    inp,ms=h.original(h.S03);print('25/25 S03 hashes verified')
    with tempfile.TemporaryDirectory(dir=h.P,prefix='harness-smoke-')as td:
        d=Path(td);z=d/'mock';s=[sys.executable,'-B',str(h.P/'harness.py')]
        subprocess.run(s+['freeze','--dest',str(z),'--source',__file__,'--scope','s03','--candidate','/bin/false','--baseline','/bin/true'],check=True,stdout=subprocess.DEVNULL)
        subprocess.run(s+['run','--dest',str(z)],check=True,stdout=subprocess.DEVNULL)
        subprocess.run(s+['audit','--dest',str(z)],check=True,stdout=subprocess.DEVNULL)
        summ=h.read(z/'formal/summary.json');assert summ['S03_915']=='BELOW_TARGET'and summ['failures']==100 and not summ['internal_failures']
        for r in h.rows(z/'formal/runs.csv'):
            assert r['status']==('NONZERO'if r['solver']=='candidate'else'INVALID')and float(r['score'])==0
        print('100/100 deliberately bad commands correctly charged zero, pairing and summary verified')
        t=h.H.limited_run(['/bin/sleep','1'],inp/'S03-20.in',d/'x.out',d/'x.err',.035,6)
        assert t['status']=='TIMEOUT'and t['score']==0
        print('timeout detected')
        t=h.H.limited_run([sys.executable,'-B','-c','import sys\ntry: x=bytearray(350000000)\nexcept MemoryError: print("out of memory",file=sys.stderr);sys.exit(9)'],inp/'S03-20.in',d/'x.out',d/'x.err',1,6)
        assert t['status']=='MEMORY_FAIL'and t['score']==0
        print('memory cap detected')
        for m in ms:
            i=inp/(m['case']+'.in');path=h.P/'dev/r1'/(m['case']+'.fused.out')
            r=h.H.validator(i,path,str(h.SCORER))
            assert r['status']=='OK'
            p=h.H.read_problem(str(i));x=h.H.score_order(p,h.H.parse_output(path),True)['score']
            assert x<=h.easy_upper(p) and x<=h.D(m['upper'])+h.D('5e-11')
        print('25/25 real previous Fused development outputs re-scored and checked against historical and analytic bounds')
    print('PASS')
if __name__=='__main__':main()
