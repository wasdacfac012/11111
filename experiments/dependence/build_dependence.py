"""在每行内重新分配后继，收益与风险保持配对。旧组不变。"""
from pathlib import Path
import csv, hashlib, json, random, subprocess, tempfile
from zipfile import ZipFile
from audit_inputs import check
SCORER="b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e"
SEED=1843219
def sha(x):
    return hashlib.sha256(x).hexdigest()

def adjust(data,number):
    rows=data.splitlines()
    n=int(rows[0].split()[0])
    rng=random.Random((SEED<<6)+number)
    k=max(2,round(n**.5))
    cls=[rng.randrange(k) for _ in range(n)]
    utility=[[rng.randrange(1000001) for _ in range(k)] for _ in range(k)]
    demand=[rng.randrange(1000001) for _ in range(n)]
    for i in range(n):
        g=rows[n+1+i].split()
        r=rows[2*n+1+i].split()
        choices=[j for j in range(n) if i!=j]
        rank=sorted(choices,key=lambda j:(int(g[j].replace(b'.',b''))-75*int(r[j].replace(b'.',b'')),j))
        def mixed(pair):
            index,j=pair
            return 5_000_000*index+(n-1)*(3*utility[cls[i]][cls[j]]+2*demand[j]),j
        destinations=[j for _,j in sorted(map(mixed,enumerate(rank)))]
        before=sorted(zip(g,r))
        pairs=[(g[j],r[j]) for j in rank]
        for j,(q,h) in zip(destinations,pairs):
            g[j],r[j]=q,h
        assert sorted(zip(g,r))==before
        rows[n+1+i]=b' '.join(g)
        rows[2*n+1+i]=b' '.join(r)
    return b'\n'.join(rows)+b'\n'

def main():
    import sys
    root=Path(__file__).resolve().parent
    original=(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root.parent/'calibrated')
    assert sha((root/'local_scorer.cpp').read_bytes())==SCORER
    assert (root/'profiles.csv').read_bytes()==(original/'profiles.csv').read_bytes()
    folder=root/'validation'
    expected=root/'fixed.sha256'
    if (root/'inputs.zip').exists() or folder.exists():
        raise SystemExit('已生成，禁止覆盖')
    sizes={int(row['point']):int(row['n']) for row in csv.DictReader((original/'profiles.csv').open())}
    witness=json.loads((original/'N87.orders.json').read_bytes())
    hashes=(original/'fixed.sha256').read_text().splitlines()
    assert len(hashes)==len(sizes)==25
    manifest=[]
    with tempfile.TemporaryDirectory(dir=root) as temp, ZipFile(original/'inputs.zip') as source:
        temp=Path(temp)
        with ZipFile(temp/'inputs.zip','w',compression=8,compresslevel=4) as dest:
            for line in hashes:
                code,name=line.split()
                case=Path(name).stem
                assert name==f'validation/{int(case):02}.in' and len(case)==2
                raw=source.read(name)
                assert sha(raw)==code
                data=adjust(raw,int(case))
                check(data,sizes[int(case)])
                key=case+'_20261208'
                out=temp/'order.txt'
                out.write_text(witness[key])
                x=temp/name
                x.parent.mkdir(exist_ok=True)
                x.write_bytes(data)
                call=subprocess.check_output([root/'local_scorer',x,out],text=True)
                assert 'valid: yes' in call
                dest.writestr(name,data)
                manifest.append(sha(data)+'  '+name+'\n')
        assert len(set(manifest))==25
        if expected.exists() and expected.read_text()!=''.join(manifest):
            raise ValueError('重建的输入和清单不匹配')
        (temp/'validation').rename(folder)
        (temp/'inputs.zip').rename(root/'inputs.zip')
        if not expected.exists():expected.write_text(''.join(manifest))
    print('25 例通过检查。',flush=True)
if __name__=='__main__':main()
