"""Recheck stored development outputs with the original standalone scorer."""
from pathlib import Path
import sys,json,hashlib,tempfile,subprocess,decimal
D=decimal.Decimal
scorer,I,G=map(lambda a:Path(a).resolve(),sys.argv[1:4])
total=bad=0
for source in sys.argv[4:]:
    for line in Path(source).read_text().splitlines():
        r=json.loads(line,parse_float=D);case=r['case']
        path=(I if case.startswith('V') else G)/(case+'.in')
        assert hashlib.sha256(path.read_bytes()).hexdigest()==r['sha256']
        total+=1
        if r['status']!='OK':
            bad+=1;assert not r['score'];continue
        with tempfile.NamedTemporaryFile('w')as f:
            print(r['order'],file=f);f.flush()
            response=subprocess.check_output([scorer,path,f.name],text=True)
            assert D(response.split('points: ')[1])==r['score']
print(json.dumps(dict(files=len(sys.argv)-4,records=total,passed=total-bad,zero=bad)))
