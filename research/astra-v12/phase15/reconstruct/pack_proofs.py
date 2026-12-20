"""Pack/unpack local integer witnesses as text. No archive paths are accepted."""
import base64, hashlib, json, lzma, sys
from pathlib import Path
here = Path(__file__).resolve().parent
names = ['S03-'+i+'.nums' for i in ('05','12','18','22')]
def main(folder, encode):
    folder.mkdir(exist_ok=True)
    index=folder/'proofs.json'
    if encode:
        sizes=[]; data=b''
        for name in names:
            d=(folder/name).read_bytes()
            sizes.append([len(d),hashlib.sha256(d).hexdigest()])
            data+=d
        b=base64.b64encode(lzma.compress(data))
        parts=[b[i:i+148000]for i in range(0,len(b),148000)]
        for i,d in enumerate(parts): (folder/f'part-{i:02}.b64').write_bytes(d+b'\n')
        index.write_text(json.dumps(dict(files=dict(zip(names,sizes)),parts=len(parts)),indent=2)+'\n')
        print('encoded',len(data),len(b),len(parts))
    else:
        x=json.loads(index.read_text())
        assert list(x['files'])==names and 0<x['parts']<=100
        b=b''.join((folder/f'part-{i:02}.b64').read_bytes().strip() for i in range(x['parts']))
        data=lzma.decompress(base64.b64decode(b,validate=True))
        for name in names:
            n,sha=x['files'][name]
            d,data=data[:n],data[n:]
            if len(d)!=n or hashlib.sha256(d).hexdigest()!=sha: raise ValueError(name)
            f=folder/name
            if not f.exists(): f.write_bytes(d)
            elif f.read_bytes()!=d: raise ValueError(f'refusing to overwrite {name}')
            print(name,sha)
        assert not data
if __name__=='__main__':
    assert __debug__ and sys.argv[1] in ('pack','unpack')
    main(here / (sys.argv[2] if len(sys.argv)>2 else 'proof'),sys.argv[1]=='pack')
