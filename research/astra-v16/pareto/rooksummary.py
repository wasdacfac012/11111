from pathlib import Path
import json,sys,collections,csv
def summarize(path):
 rows=collections.defaultdict(dict)
 for line in Path(path).read_text().splitlines():
    r=json.loads(line); rows[r['case']][r['solver']]=r
 out=csv.writer(sys.stdout);keys=list(next(iter(rows.values())))
 out.writerow(['case',*keys,*['diff_'+key for key in keys[1:]],*['sec_'+key for key in keys],*['cpu_'+key for key in keys],*['status_'+key for key in keys]])
 sums=[0]*len(keys)
 for case,S in rows.items():
    if len(S)!=len(keys):continue
    scores=[S[key]['score'] for key in keys]
    sums=[x+y for x,y in zip(sums,scores)]
    out.writerow([case,*scores,*[round(s-scores[0],10) for s in scores[1:]],*[S[key]['wall'] for key in keys],*[S[key]['cpu'] for key in keys],*[S[key]['status'] for key in keys]])
 out.writerow(['Total',*[round(s,10) for s in sums],*[round(s-sums[0],10) for s in sums[1:]]])
summarize(sys.argv[1])
