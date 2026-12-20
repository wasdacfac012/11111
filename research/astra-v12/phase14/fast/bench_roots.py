#!/usr/bin/env python3
"""Read-only development witness audit. No solver executions, no frozen changes.
Use --csv PATH to write a new manifest, or stdout; no overwrite."""
import argparse,csv,hashlib,json,collections,sys
from pathlib import Path
from decimal import Decimal,localcontext
P=Path(__file__).resolve().parent
ROOT=P.parent.parent

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):
    with p.open() as f:return list(csv.DictReader(f))

def read_problem(p):
    f=iter(p.read_bytes().split())
    def i():return int(next(f))
    def milli():
        a,_,b=next(f).partition(b'.')
        assert len(b)<=3 and not a.startswith(b'-')
        return int(a or b'0')*1000+int((b+b'000')[:3])
    n,L,B=i(),i(),i()
    q,o,pin,pout=[],[],[],[]
    for _ in range(n):q.append(milli());o.append(i());pin.append(i());pout.append(i())
    g=[[milli() for _ in range(n)] for _ in range(n)]
    r=[[milli() for _ in range(n)] for _ in range(n)]
    ed=[(i()-1,i()-1) for _ in range(i())]
    win=[(i()-1,i()-1) for _ in range(n)]
    assert next(f,None) is None
    return n,L,B,q,o,pin,pout,g,r,ed,win

def check(pr,p):
    n,L,B,q,o,pin,pout,g,r,ed,win=pr
    tok=p.read_bytes().split()
    assert len(tok)==n and all(t.isdigit() for t in tok)
    seq=[int(t)-1 for t in tok]
    assert set(seq)==set(range(n))
    pos=[0]*n
    bill=G=R=0
    for t,j in enumerate(seq):
        pos[j]=t
        assert win[j][0]<=t<=win[j][1]
        bill+=L*pin[j]+o[j]*pout[j]
        L+=o[j]
        if t:G+=g[seq[t-1]][j]; R+=r[seq[t-1]][j]
    assert all(pos[a]<pos[b] for a,b in ed)
    assert bill<=B
    with localcontext() as ctx:
        ctx.prec=100
        den=sum(q)+100000*(n-1)
        quality=Decimal(sum(q)+G)/den if den else Decimal(1)
        score=Decimal(100)*quality*(-Decimal(bill)/B-Decimal(R)/500000).exp()
    return score,bill,G,R

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--csv',type=Path)
    a=ap.parse_args()
    # Each group is kept separate; one row equals one prior execution, not best-of.
    sets=[
        ('dev_mixed_412','phase12/dev','phase12/dev_baseline','4.12'),
        ('dev_mixed_160','phase12/dev','phase12/dev_baseline_160','1.60'),
        ('dev_mixed_200','phase12/dev','phase12/dev_baseline_200','2.00'),
        ('dev_v47_vs_mixed','phase12/dev','phase13/v47_vs_mixed_dev','4.12'),
        ('historical','phase12/historical','phase12/historical_A','4.12'),
        ('chain_v12','phase12/chain_exact_bench','phase12/chain_exact_bench','3.65'),
        ('chain_v13','phase13/chain_resource_dev','phase13/chain_resource_dev','3.65'),
    ]
    work=collections.defaultdict(list)
    for name,data,run,budget in sets:
        dp,rp=ROOT/data,ROOT/run
        manifest={r['case']:r for r in load(dp/'manifest.csv')} if (dp/'manifest.csv').exists() else {}
        if (rp/'config.json').exists():
            cfg=json.loads((rp/'config.json').read_text())
            assert Decimal(budget)==Decimal(str(cfg['internal'])), (name,cfg['internal'])
            assert cfg['manifest_sha']==sha(dp/'manifest.csv')
        for lineno,r in enumerate(load(rp/'runs.csv'),2):
            case=r['case']; mode=r.get('solver',r.get('mode'))
            ip=dp/'inputs'/f'{case}.in'
            if not ip.exists() and name=='chain_v13': ip=ROOT/'phase12/chain_exact_bench/inputs'/f'{case}.in'
            op=rp/f'r{r["round"]}'/f'{case}.{mode}.out'
            assert ip.exists(),ip
            expected=manifest.get(case,{}).get('sha256',r.get('sha256'))
            work[ip].append((name,run,budget,case,mode,expected,op,r,lineno))
    def rel(p):return str(p.relative_to(ROOT))
    rows=[]
    count=collections.Counter(); totals=collections.defaultdict(Decimal)
    for ip,jobs in sorted(work.items()):
        p=read_problem(ip); ih=sha(ip)
        for name,run,budget,case,mode,expected,op,r,lineno in jobs:
            assert ih==expected and int(r['n'])==p[0],(ip,expected)
            oh=sha(op) if op.is_file() else ''
            if r.get('out_sha256'):
                assert oh==r['out_sha256'],(op,oh,r['out_sha256'])
            if r['status']=='OK':
                score,cost,gain,risk=check(p,op)
                assert (cost,gain,risk)==tuple(int(r[k])for k in ('cost','gain_milli','risk_milli')),(op,r)
                assert abs(score-Decimal(r['score']))<=Decimal('5.1e-10'),(op,r['score'],score)
                if r.get('decimal_score'):
                    assert abs(score-Decimal(r['decimal_score']))<=Decimal('1e-56'),(op,r['decimal_score'],score)
            else:
                score=Decimal(0);cost=gain=risk=''
                assert Decimal(r['score'])==0,(op,r)
            row=dict(group=name,case=case,n=p[0],role='development-only',input=rel(ip),input_sha256=ih,record=run+'/runs.csv',csv_line=lineno,round=r['round'],solver=mode,branch=r.get('program',''),internal_s=budget,external_s='4.30',output=rel(op),output_sha256=oh,status=r['status'],recorded_score=r['score'],decimal_score=str(score),cost=cost,gain_milli=gain,risk_milli=risk,original_wall_s=r['wall_s'],original_rss_kib=r['rss_kib'])
            rows.append(row)
            key=name,mode,r['round'],r['status']
            count[key]+=1
            totals[name,mode,r['round']]+=score
    out=a.csv.open('x',newline='') if a.csv else sys.stdout
    w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    if a.csv:out.close()
    print('Distinct inputs',len(work),'recorded executions',len(rows),file=sys.stderr)
    for k,v in sorted(count.items()):print(*k,'count',v,file=sys.stderr)
    for k,v in sorted(totals.items()):print(*k,'sum',v,file=sys.stderr)
    print('All stored input/output hashes, statuses and OK-witness 100-digit scores checked; no timing reruns.',file=sys.stderr)
if __name__=='__main__':main()
