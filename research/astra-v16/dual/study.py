"""Offline only. A development anchor must be supplied. No timed solver claims."""
import csv,pathlib,subprocess,sys,hashlib,tempfile,resource,decimal
D=decimal.Decimal
binary,scorer,inputs,warm,outputs=map(lambda p:pathlib.Path(p).resolve(),sys.argv[1:])
outputs.mkdir(parents=True,exist_ok=True)
def score(f,path):
    r=subprocess.run([scorer,f,path],check=True,text=True,capture_output=True).stdout
    assert 'valid: yes' in r
    return D(r.split('points: ')[1])
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def memory():
    resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
with open('study.csv','w',newline='') as out:
    w=csv.writer(out)
    w.writerow('case before after delta n queries root_closed tree_closed row_reoptimizations popped improvements internal_seconds input_sha256 warm_sha256 output_sha256'.split())
    for a in sorted(warm.glob('*.out')):
        if not a.stem.isdecimal():continue
        f=inputs/('V'+a.stem+'.in')
        o=outputs/a.name
        with f.open('rb') as i,o.open('wb') as v:
            r=subprocess.run([binary,a,'0','C','1200'],stdin=i,stdout=v,stderr=subprocess.PIPE,check=True,text=True,timeout=4.3,preexec_fn=memory)
        x=score(f,a);y=score(f,o);row=r.stderr.split()
        assert abs(y-D(row[2]))<=D('0.000000001') and abs(x-D(row[1]))<=D('0.000000001') and y>=x
        w.writerow([a.stem,x,y,y-x,row[0],*row[9:],digest(f),digest(a),digest(o)])
        out.flush()
