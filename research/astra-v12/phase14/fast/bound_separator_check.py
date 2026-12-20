#!/usr/bin/env python3
"""Offline diagnostic only, using archived development instances/routes and structural exhaustive cases."""
import pathlib, subprocess, csv, json, time
root=pathlib.Path(__file__).resolve().parents[2]
d=root/'phase14/fast'
bin=d/'bound_separator'
small=root/'phase12/small_exact/inputs'
dev=root/'phase12/dev'
def run(case,inp,extra):
    t=time.monotonic()
    try:
        with inp.open('rb') as f:
            q=subprocess.run([str(bin),*map(str,extra)],stdin=f,capture_output=True,text=True,timeout=20)
        row=json.loads(q.stdout)
        if q.returncode!=0 or not row['audit_ok']:
            raise RuntimeError(f'{q.returncode}, {q.stderr}, {q.stdout}')
        return dict(case=case,wall=time.monotonic()-t,**row)
    except Exception as e:
        print(case,'FAILED',repr(e),flush=True)
        return dict(case=case,wall=time.monotonic()-t,error=str(e))
def save(name,rows):
    with (d/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader();w.writerows(rows)
rows=[]
for f in sorted(small.glob('*.in')):
    rows.append(run(f.stem,f,['audit']))
save('bound_separator_small.csv',rows)
print('SMALL',len(rows),'failed',sum('error' in x for x in rows),'paths',sum(x.get('audit_paths',0) for x in rows),'seconds',sum(x['wall'] for x in rows),flush=True)
rows=[]
for x in csv.DictReader((dev/'manifest.csv').open()):
    k=x['case']
    extra=[root/'phase12'/('dev_baseline'+s)/'r1'/f'{k}.baseline.out' for s in ('','_160','_200')]
    row=run(k,dev/'inputs'/f'{k}.in',extra)
    rows.append(dict(type=x['type'],**row))
    print(k,x['type'],{key:row.get(key) for key in ('forced_cuts','central_min_cut_upper','routes','nontrivial','budget_legal','win_all','wall')}, flush=True)
save('bound_separator_development.csv',rows)
print('DEV',len(rows),'failed',sum('error' in x for x in rows),'seconds',sum(x['wall'] for x in rows),flush=True)
