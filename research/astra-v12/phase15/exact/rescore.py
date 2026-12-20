from pathlib import Path
import csv,re,subprocess
h=Path(__file__).resolve().parent
for c in ['interval100','interval62','expand105']:
    vals=list(csv.DictReader((h/c/'scores.csv').open()))
    with (h/c/'rescore.csv').open('w') as target:
        w=csv.writer(target)
        w.writerow(['s','valid','before','after','gain','returncode'])
        for z in vals:
            s='S03-'+z['s']
            p=subprocess.run([h.parent.parent/'phase13/bin/scorer',h.parent/'s03'/(s+'.in'),h/c/(s+'.out')],capture_output=True,text=True)
            out=p.stdout+p.stderr
            valid='valid: yes' in out
            score=float(re.search('points: ([.0-9]+)',out)[1]) if valid else 0
            assert abs(score-float(z['best']))<1e-8
            w.writerow([s,valid,z['initial'],score,score-float(z['initial']),p.returncode])
    print(c,len(vals),sum(float(z['gain'])for z in vals),sum(int(z['complete'])for z in vals),sum(int(z['roots'])for z in vals),max(float(z['wall'])for z in vals),max(int(z['rss'])for z in vals))
