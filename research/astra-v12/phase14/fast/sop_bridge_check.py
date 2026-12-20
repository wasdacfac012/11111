#!/usr/bin/env python3
"""Independent exhaustive 4-cut path-preserving block-swap validation."""
from sop_check import *
def brute_bridge(p,seq,one=False):
    best=score_order(p,seq)['score'];legal=0
    for l,m,k,r in itertools.combinations(range(p.n+1),4):
        if one and k-m!=1:continue
        t=seq[:l]+seq[k:r]+seq[m:k]+seq[l:m]+seq[r:];at={i:j for j,i in enumerate(t)}
        if any(not p.win[i][0]<=j<=p.win[i][1]for j,i in enumerate(t)) or any(at[a]>=at[b]for a,b in p.edges):continue
        legal+=1
        try:z=score_order(p,t)['score']
        except ValueError:continue
        best=max(best,z)
    return best,legal
def main():
    exe=sys.argv[1];rng=random.Random(140315);allok=0;wins=0;only=0
    with tempfile.TemporaryDirectory()as tmp:
        tmp=Path(tmp);fn=tmp/'p.in';wi=tmp/'p.w';out=tmp/'p.out';rows=[]
        for k in range(200):
            p,seq=make(rng,rng.randrange(5,11),k);write_prob(fn,p);wi.write_text(' '.join(str(i+1)for i in seq))
            a,b,c,_=brute(p,seq);z,ns=brute_bridge(p,seq);d=run(exe,fn,wi,out);got=score_order(p,parse_output(out))['score']
            assert abs(got-z)<1e-9 and int(d['swaps'])==ns and d['complete']=='1',(k,z,got,d)
            allok+=1;wins+=z>a+1e-9;only+=z>c+1e-9
            z1,n1=brute_bridge(p,seq,True)
            with open(fn,'rb')as f,open(out,'wb')as zo:
                r=subprocess.run([exe,str(wi),'1','1','2'],stdin=f,stdout=zo,stderr=subprocess.PIPE,timeout=15)
            assert r.returncode==0,r.stderr
            d1=dict(zip(r.stderr.decode().split()[::2],r.stderr.decode().split()[1::2]))
            got1=score_order(p,parse_output(out))['score'];assert abs(got1-z1)<1e-9 and int(d1['swaps'])==n1 and d1['complete']=='1' and d1['domain']=='singleton-center'
            rows.append([k,p.n,a,b,c,z,got,d['swaps'],d['positive'],z1,got1,n1])
        print('synthetic both domains checked',allok,'bridge improved',wins,'bridge beyond pair optimum',only)
        with (ROOT/'phase14/fast/sop_bridge_small.csv').open('w')as f:
            cw=csv.writer(f);cw.writerow('case n start single pair bridge found legal_moves positive singleton_best singleton_found singleton_moves'.split());cw.writerows(rows)
        rows=[]
        for case in ('D1-01','D1-03','D1-05','D1-12','DS-04','DS-06','DS-08'):
            fn=ROOT/'phase12/dev/inputs'/f'{case}.in';wi=ROOT/'phase13/v47_vs_mixed_dev/r1'/f'{case}.baseline.out';p=read_problem(str(fn))
            d=run(exe,fn,wi,out);start=score_order(p,parse_output(wi))['score'];got=score_order(p,parse_output(out))['score']
            assert abs(got-float(d['best']))<1e-9 and abs(start-float(d['original']))<1e-9
            rows.append(dict(case=case,n=p.n,start=start,best=got,delta=got-start,**{k:d[k]for k in ('swaps','positive','complete','sec','wall')}))
            print(rows[-1])
        with (ROOT/'phase14/fast/sop_bridge_dev.csv').open('w')as f:
            cw=csv.DictWriter(f,fieldnames=rows[0].keys());cw.writeheader();cw.writerows(rows)
if __name__=='__main__':main()
