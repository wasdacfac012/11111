from pathlib import Path
import subprocess,sys,csv,json,hashlib
exe,hist,fresh=map(lambda p:Path(p).resolve(),sys.argv[1:4])
for prefix,root in [('proof',hist),('extra',fresh)]:
 for row in csv.DictReader(open(prefix+'.csv')):
    case=row['case'];data=(root/(case+'.in')).read_bytes()
    assert hashlib.sha256(data).hexdigest()==row['sha256']
    r=subprocess.run([exe],input=data,capture_output=True,check=True)
    assert int(r.stderr)==int(row['root_cut_x2'])
    u=next(z for z in map(json.loads,open(prefix+'_first.jsonl'))if z['case']==case and z['mode'])
    assert u['bill']==int(row['min_bill_proven'])
    print(json.dumps(dict(case=case,sha256=row['sha256'],lb2=int(r.stderr),upper=u['bill'],route=[int(x)-1 for x in u['order'].split()],flow=[list(map(int,l.split()))for l in r.stdout.splitlines()])),flush=True)
