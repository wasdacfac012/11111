"""Summarize original prices and integer projections, without combining dependent improvements."""
from pathlib import Path
from hashlib import sha256
from decimal import Decimal as D
import csv,sys
root=Path(__file__).resolve().parent
ins=Path(sys.argv[1])
prices=Path(sys.argv[2])
certs=Path(sys.argv[3])
prior=Path(sys.argv[4])
def sha(p):return sha256(p.read_bytes()).hexdigest()
with prior.open(encoding='utf-8-sig') as f:old={r['case']:r for r in csv.DictReader(f)}
total=sum(D(x['upper']) for x in old.values())
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow('case previous span_bound projected_bound mode step offset extra_integer_wrt_span extra_wrt_span gain_wrt_previous input_sha prices_sha cert_sha'.split())
for x in ['05','12','18','22']:
    key='S03-'+x
    rows=list(csv.DictReader((root/(x+'.csv')).open()))
    base=rows[0]
    best=max(rows,key=lambda r:int(r['total']))
    if len(rows)!=3*int(base['k'])+1 or base['mode']!='base':raise ValueError(key+' incomplete')
    source=sha(ins/(key+'.in'))
    if source!=old[key]['input_sha']:raise ValueError(key+' input differs')
    bound=D(best['upper'])
    reduction=D(old[key]['upper'])-bound
    total-=max(D(0),reduction)
    w.writerow([key,old[key]['upper'],base['upper'],best['upper'],best['mode'],best['step'],best['offset'],int(best['total'])-int(base['total']),D(base['upper'])-bound,reduction,source,sha(prices/(key+'.nums')),sha(certs/(x+'.cert'))])
print('Ledger starting at',prior,'after four replacements:',total,file=sys.stderr)
