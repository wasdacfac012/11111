"""Run the original Linux scorer on archived orders. Keep existing runs untouched."""
import csv, json, hashlib, subprocess, tempfile, sys
from pathlib import Path
from decimal import Decimal
HERE=Path(__file__).resolve().parent
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def verify(exe,tag):
    folder=HERE/'evidence'/tag
    meta=json.loads((folder/'meta.json').read_bytes())
    src=HERE/('original.cpp' if tag=='base' else tag+'.cpp')
    if meta['source_sha']!=sha(src):raise ValueError(str(src))
    if meta['manifest']!=sha(HERE/'S03.sha256'):raise ValueError('S03 manifest')
    if meta['scorer_src']!=sha(Path('local_scorer.cpp')):raise ValueError('scorer')
    orders=json.loads((folder/'orders.json').read_bytes())
    totals={k:Decimal(0)for k in (20261208,4018813,7388503)}
    expected={(f'S03-{i:02d}',s) for i in range(1,26) for s in totals}
    assert len(orders)==len(expected)
    out=exe.with_suffix('.out')
    for r in csv.DictReader((folder/'results.csv').open()):
        key=r['case'];seed=int(r['seed'])
        expected.remove((key,seed))
        out.write_bytes(orders[f'{key}_{seed}.out'].encode())
        assert r['sha256']==sha(out)
        lines=subprocess.check_output([exe,Path('inputs')/(key+'.in'),out],text=True)
        res=dict(line.split(': ',1)for line in lines.splitlines()if ': 'in line)
        assert res['valid']=='yes' and r['valid']=='1' and r['code']=='0'
        assert res['points']==r['points'] and r['gain']==res['gain'] and r['risk']==res['risk']
        assert r['cost']==res['cost'].split()[0]
        assert float(r['seconds'])<=5 and int(r['rss_kib'])<=262144
        totals[seed]+=Decimal(r['points'])
    assert not expected
    summary=json.loads((folder/'summary.json').read_bytes())
    assert [str(v)for v in totals.values()]==summary['totals']
    print(tag,'75/75',*(str(v)for v in totals.values()),'mean',f'{sum(totals.values())/3:.10f}',flush=True)
    return sum(totals.values())
if __name__=='__main__':
    h='f313976b6b6e16cb5fc2ce407b72a733a78000bffbceb31c08bd01bf8eedbaaf'
    assert sha(HERE/'S03.sha256')==h
    for line in (HERE/'S03.sha256').read_text().splitlines():
        digest,name=line.split()
        assert digest==sha(Path('inputs')/name)
    assert sha(Path('local_scorer.cpp'))=='b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e'
    with tempfile.TemporaryDirectory() as work:
        exe=Path(work)/'judge'
        subprocess.run(['g++','-std=c++23','-O2','local_scorer.cpp','-o',exe],check=True)
        base=verify(exe,'base')
        for v in (sys.argv[1:] or sorted(p.name for p in (HERE/'evidence').iterdir() if p.is_dir() and p.name!='base')):
            print(v,'delta',f'{(verify(exe,v)-base)/3:+.10f}')
