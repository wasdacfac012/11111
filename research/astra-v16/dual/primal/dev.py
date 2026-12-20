from pathlib import Path
import csv, subprocess, sys
scorer, source, logs, dir_out=sys.argv[1:]
meta={r['case']:r for r in csv.DictReader(open(source+'/manifest.csv'))}
def score(f,p):
    z=subprocess.check_output([scorer,f,p],text=True)
    assert 'valid: yes' in z
    return float(z.strip().split()[-1])
def store():
    out=csv.writer(sys.stdout)
    out.writerow("mode,case,type,reward,n,budget,sha256,before,after,delta,roots,closed,opened,leaves,improved,rounds,degenerate,internal_timer".split(","))
    for file in logs.split(','):
        for row in csv.reader(open(file)):
            mode,i=row[:2]
            m=meta["V"+i]
            f=Path(source)/"inputs"/("V"+i+".in")
            p=Path(dir_out)/("s"+mode+i)
            before=score(f,"../../open/eval/"+i+".base")
            after=score(f,p)
            assert abs(float(row[4])-after)<1e-8
            out.writerow([mode,m['case'],m['type'],m['reward'],m['n'],m['budget'],m['sha256'],before,after,round(after-before,10)]+row[6:])
store()
