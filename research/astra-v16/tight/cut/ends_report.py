"""Recheck forward and two-ended development attempts."""
import csv,re,subprocess as sp,sys
from pathlib import Path
from decimal import Decimal as D
HERE=Path(__file__).resolve().parent
inputs,scorer=map(Path,sys.argv[1:3])
anchors={r['case']:D(r['v15a'])for r in csv.DictReader((HERE/'by_case.csv').open())}
with (HERE/'ends.csv').open('w')as f:
 w=csv.writer(f);w.writerow('case,mode,status,score,anchor,change,nodes,leaves,queued,restored,carried,sec'.split(','))
 for folder in ('direct','twoside','reserve','forward'):
   for out in sorted((HERE/folder).glob('*.out')):
      c='V'+out.stem
      data=out.with_suffix('.log').read_text().split()
      stats=dict(zip(data[::2],data[1::2]))
      if not out.read_text().strip():
         assert D(stats['score'])<0
         status='no_solution';score=D(0)
      else:
         status='ok'
         result=sp.check_output([scorer.resolve(),inputs/(c+'.in'),out],text=True)
         assert 'valid: yes'in result
         score=D(re.search(r'points: ([0-9.]+)',result)[1])
         assert abs(score-D(stats['score']))<D('1e-8')
      anchor=anchors.get(c,'')
      w.writerow([c,folder,status,score,anchor,score-anchor if anchor else '',*[stats[k]for k in ('nodes','leaves','queued','restored','carried','sec')]])
