import json,sys,csv,re
from pathlib import Path
from decimal import Decimal as D
allrows={}
for line in Path(sys.argv[1]).read_text().splitlines():
    r=json.loads(line,parse_float=D)
    allrows.setdefault(r['case'],{})[r['solver']]=r
w=csv.writer(sys.stdout);modes=['none','quadratic','allmasks']
w.writerow(['case',*modes,'quad_diff','all_diff',*['wall_'+p for p in modes],*['status_'+p for p in modes]])
s=[D(0)]*3
for case,group in allrows.items():
    if len(group)!=3:continue
    v=[group[k]['score'] for k in modes]
    w.writerow([case,*v,v[1]-v[0],v[2]-v[0],*[round(group[k]['wall'],6) for k in modes],*[group[k]['status'] for k in modes]])
    s=[a+b for a,b in zip(v,s)]
w.writerow(['Total',*s,s[1]-s[0],s[2]-s[0]])
