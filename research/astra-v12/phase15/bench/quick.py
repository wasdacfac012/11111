#!/usr/bin/env python3
"""Single-core S03 development diagnostics, with optional saved Fused root as {witness}."""
import sys,os,shlex,json,argparse
from pathlib import Path
sys.dont_write_bytecode=True
import harness as h
def main():
    os.chdir(h.ROOT)
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--candidate',required=True,help='executable [arguments], {limit} {seed} {witness} placeholders')
    a.add_argument('--dest',required=True,type=Path)
    a.add_argument('--cases',help='1,2,3,5,7 or all',default='all')
    a.add_argument('--limit',type=float,default=4.05)
    a.add_argument('--external',type=float,default=4.3)
    o=a.parse_args()
    cpus=sorted(os.sched_getaffinity(0));h.need(len(cpus)==1,'taskset -c ONE_CORE')
    inp,met=h.original(h.S03)
    if o.cases!='all':
        ids={f'S03-{int(e):02d}'for e in o.cases.split(',')};met=[m for m in met if m['case']in ids]
        h.need(len(ids)==len(met)and met,'unknown S03 sample')
    prev={x['case']:x for x in h.rows(h.P/'dev/runs.csv')}
    reuse='{witness}'in o.candidate
    cmd=h.command(o.candidate.replace('{witness}', '__WITNESS__'))
    d=o.dest.resolve();d.mkdir(exist_ok=False,parents=True)
    h.dump(d/'dev_config.json',dict(formal=False,candidate=cmd,uses_saved_witness=reuse,extra_time=reuse,seed=h.SEEDS[0],limit=o.limit,external=o.external,cpu=cpus[0],source_sha=h.sha(__file__),binary_sha=h.sha(cmd['command'][0]),cases=[m['case']for m in met]))
    runs=[]
    for m in met:
        c=m['case'];root=prev[c];w=h.P/'dev/r1'/f'{c}.fused.out'
        h.need(root['status']=='OK'and h.sha(w)==root['out_sha256'],c)
        sol={'candidate':dict(kind='command',command=[s.replace('__WITNESS__',str(w))for s in cmd['command']])}
        j=(str(inp/(c+'.in')),m,1,'command',sol,str(d),str(h.SCORER),None,o.limit,o.external,h.SEEDS[0],cpus[0])
        r,=h.job(j);points=h.D(str(r['score']))
        r.update(upper=m['upper'],fused_score=root['score'],fused_wall=root['wall_s'],delta=points-h.D(root['score']),gap=max(h.D(0),h.D(m['upper'])-points),extra_time_warm=reuse,witness_sha=root['out_sha256']if reuse else '')
        runs.append(r);h.H.save_csv(d/'quick.csv',runs)
        print(c,r['status'],r['score'],r['delta'],r['gap'],flush=True)
    summary=dict(formal=False,extra_time_warm=reuse,n=len(runs),statuses=dict(h.Counter(r['status']for r in runs)),score=sum(h.D(str(r['score']))for r in runs),delta=sum(r['delta']for r in runs))
    h.dump(d/'dev_summary.json',summary);print(json.dumps(summary,default=str))
if __name__=='__main__':main()
