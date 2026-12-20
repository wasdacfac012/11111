from pathlib import Path
import csv,sys,json
from decimal import Decimal as D
upper={r['case']:r for r in csv.DictReader(open('certupper.csv'))}
records={}
for line in Path('certdev.jsonl').read_text().splitlines():
 r=json.loads(line,parse_float=D)
 records.setdefault(r['case'],{})[r['solver']]=r
hist={r['原文件名'][:-3]:r for r in csv.DictReader(open(sys.argv[1],encoding='utf-8-sig')) if r['题号'].startswith('I')}
def ratio(a,b):return round(a/b,7) if b else ''
with open('certdev.csv','w')as out:
 w=csv.writer(out);w.writerow('case type v11_archive prices blocks diff root_bound bound_minus_blocks status_prices status_blocks wall_prices wall_blocks arc_fraction slot_fraction'.split())
 for case,rr in records.items():
    r=rr['blocks'];q=rr['prices'];h=hist[case];u=upper[case]
    assert u['hash']==h['输入SHA256']==r['sha256']==q['sha256']
    values=dict(x.split('=') for x in r.get('log','').split() if x.count('=')==1)
    fractions=[ratio(int(values.get(x+'_gain',0)),int(values.get(x+'_gap',0))) for x in ['edge','slot']]
    w.writerow([case,h['类别'],h['V11_均分'],q['score'],r['score'],r['score']-q['score'],u['upper'],D(u['upper'])-r['score'],q['status'],r['status'],q['wall'],r['wall'],*fractions])
with open('rook_gaps.csv','w')as out:
 w=csv.writer(out);w.writerow('case mean_base mean_rook diff root_bound bound_minus_rook'.split())
 for r in csv.DictReader(open('rook_paired.csv')):
    case=r['case']
    if case not in upper:continue
    u=upper[case];assert r['sha256']==u['hash']
    w.writerow([case,r['mean_base'],r['mean_rook'],r['difference'],u['upper'],D(u['upper'])-D(r['mean_rook'])])
