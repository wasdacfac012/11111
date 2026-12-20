"""Replay all synthetic proof and timeout records, including exact input hashes."""
from pathlib import Path
import tempfile,csv,subprocess,json,hashlib,sys
from certdfs_check import D,generate
def group(path):
 return {r['case']:r for r in map(json.loads,Path(path).read_text().splitlines())}
scorer=Path(sys.argv[1]).resolve()
taxmode='tax' in sys.argv[2:]
prefix='certtax_' if taxmode else 'certdfs_'
tables=[{} if taxmode else group('certdfs_dev.jsonl')]+[group(prefix+kind+'.jsonl') for kind in ('regular','reverse')]
w=csv.writer(sys.stdout)
names=['prices','blocks']
headers=['case','fresh_seed','p1','b1','p2','b2','mean_prices','mean_blocks','delta','known_optimum','pruned_extra','crossed','nodes_plain','nodes_group','status_dev_p','status_dev_b','status_r1_p','status_r1_b','status_r2_p','status_r2_b']
if taxmode:headers=[s.replace('mean_blocks','mean_tax').replace('mean_prices','mean_blocks').replace('nodes_group','nodes_tax').replace('nodes_plain','nodes_group')for s in headers]
w.writerow(headers)
for idx,n in enumerate((12,16,20,24,30,36,48)):
 for a,kind in enumerate(('full','flat','chain','wide')):
    t=18000+100*idx+a;case=kind+str(n);data,merit=generate(t,n,kind)
    assert all(case in tab for tab in tables[1:])
    scores=[];status=[];values=[];known=set();best={}
    with tempfile.TemporaryDirectory()as folder:
       inf=Path(folder)/'input';inf.write_bytes(data)
       for groupno,table in enumerate(tables):
          if groupno==0 and taxmode:
             status.extend(['','']);continue
          spec=table[case]
          assert hashlib.sha256(data).hexdigest()==spec['sha256']
          for mode in names:
             r=spec[mode]
             score=D(r['score']);status.append(r['status'])
             if groupno:scores.append(score)
             values.append(score)
             if r['status'] in ('time','complete'):
                out=Path(folder)/'route';out.write_text(r['order']+'\n')
                rec=subprocess.check_output([scorer,inf,out],text=True)
                assert abs(D(rec.split('points: ')[1])-score)<D('0.000000000051')
                if r['status']=='complete':
                    known.add(score)
                    if mode in best:assert best[mode]['nodes']==r['nodes']
                    best[mode]=r
             else:assert score==0
    assert len(known)<=1
    if known:assert max(values)==next(iter(known))
    def num(obj,key):return best.get(obj,{}).get(key,'')
    m0=(scores[0]+scores[2])/2;m1=(scores[1]+scores[3])/2
    w.writerow([case,spec['seed'],*[round(v,10) for v in scores],round(m0,10),round(m1,10),round(m1-m0,10),round(next(iter(known)),10)if known else '',num('blocks','extra'),num('blocks','crossed'),num('prices','nodes'),num('blocks','nodes'),*status])
