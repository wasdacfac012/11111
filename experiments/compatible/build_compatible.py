"""只改第二组优选搭档的分布，检验输出量与后继输入单价相关的假设。"""
from pathlib import Path
import csv, hashlib, json, random, subprocess, tempfile
from zipfile import ZipFile
from audit_inputs import check
SCORER="b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e"
SEED=17592893
def sha(x):
    return hashlib.sha256(x).hexdigest()

def adjust(data,number):
    rows=data.splitlines()
    n=int(rows[0].split()[0])
    if n<4:
        return data
    rng=random.Random((SEED<<6)+number)
    def ranks(k):
        values=[int(row.split()[k]) for row in rows[1:n+1]]
        order=sorted(range(n),key=lambda i:(values[i],i))
        result=[0]*n
        for rank,i in enumerate(order):
            result[i]=rank
        return result
    tokens=ranks(1)
    fees=ranks(2)
    def mismatch(i,j):
        return abs(tokens[i]+fees[j]-(n-1))
    size=min(n-2,max(3,round(n**.5)))
    g=[rows[n+1+i].split() for i in range(n)]
    r=[rows[2*n+1+i].split() for i in range(n)]
    def best(i):
        p=round(.24*n)
        def score(j):
            return int(g[i][j].replace(b'.',b''))-p*int(r[i][j].replace(b'.',b''))
        return sorted((j for j in range(n) if i!=j),key=lambda j:(-score(j),j))[:size]
    edges=[best(i) for i in range(n)]
    masks=list(map(set,edges))
    before=[sorted(zip(a,b)) for a,b in zip(g,r)]
    counts=[sum(j in s for s in masks) for j in range(n)]
    def distance():
        return sum(mismatch(i,j) for i in range(n) for j in edges[i])
    a=distance()
    for _ in range(2*size*n):
        i=rng.randrange(n)
        j=rng.randrange(n)
        if i==j:
            continue
        x,y=rng.randrange(size),rng.randrange(size)
        u=edges[i][x]
        v=edges[j][y]
        if i==v or j==u or v in masks[i] or u in masks[j]:
            continue
        prev=mismatch(i,u)+mismatch(j,v)
        if mismatch(i,v)+mismatch(j,u)>=prev:
            continue
        edges[i][x]=v
        edges[j][y]=u
        for z,h,l in ((i,u,v),(j,v,u)):
            masks[z].remove(h)
            masks[z].add(l)
            g[z][h],g[z][l]=g[z][l],g[z][h]
            r[z][h],r[z][l]=r[z][l],r[z][h]
    assert distance()<=a
    # 排名并列时，记录的优选集合允许在相同效用内任意选择。
    for i in range(n):
        p=round(.24*n)
        def value(j):
            return int(g[i][j].replace(b'.',b''))-p*int(r[i][j].replace(b'.',b''))
        assert len(masks[i])==size and i not in masks[i]
        assert min(map(value,masks[i]))>=max(value(j) for j in range(n) if j!=i and j not in masks[i])
        assert sorted(zip(g[i],r[i]))==before[i]
        rows[n+1+i]=b' '.join(g[i])
        rows[2*n+1+i]=b' '.join(r[i])
    assert counts==[sum(j in s for s in masks) for j in range(n)]
    print(number,size,a,distance(),flush=True)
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
