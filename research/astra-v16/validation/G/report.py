#!/usr/bin/env python3
"""Summarize frozen paired V16e vs V17 runs. Reads data only, no solver execution.

Run after the paired runner (and optionally collect.py):
    python3 report.py
    python3 report.py /path/to/results --out /path/to/reports --require-bounds

Files follow the E convention: by_case.csv, by_family.csv, failures.csv.
The upper/gap fields always use the original gaps.csv relaxation, including
on rows where a solver reports an exact solution. A gap is not a lost score.
Missing bounds stay empty. A solver proof is a logged claim, not a new audit.
"""
from pathlib import Path
from decimal import Decimal as D, getcontext
from collections import Counter
import argparse, csv, json, re

getcontext().prec = 48
HOME = Path(__file__).resolve().parent
SIDES = ('baseline', 'candidate')
SCORES = ('baseline1','baseline2','baseline','candidate1','candidate2','candidate','delta')
EPS = D('5.1e-11')


def ensure(flag, text):
    if not flag:
        raise ValueError(text)


def rows(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def indexed(items, key):
    data = {}
    for item in items:
        i = key(item)
        ensure(i not in data, f'duplicate entry {i}')
        data[i] = item
    return data


def write(path, data, columns=None):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=columns or data[0].keys())
        w.writeheader()
        w.writerows(data)


def diagnostic(path, ok):
    text = path.read_text(errors='replace') if path.exists() else ''
    # Old engines print a fused branch separately. Only the last summary
    # dictionary represents the actual dispatcher decision.
    z = {}
    for line in reversed(text.splitlines()):
        try:
            obj = json.loads(line)
        except ValueError:
            continue
        if isinstance(obj, dict) and any(k in obj for k in ('global_exact','proof','mode','stages')):
            z = obj
            break
    branches = re.findall(r'fused branch=([\w-]+)', text)
    family = z.get('family') or (branches[-1] if branches else '')
    exact = z.get('global_exact')
    if exact is None and z.get('proof') in ('GLOBAL_OPTIMUM','INCUMBENT'):
        exact = z['proof'] == 'GLOBAL_OPTIMUM'
    proof = ('GLOBAL_OPTIMUM' if exact is True else
             'INCUMBENT' if exact is False else 'UNKNOWN')
    return dict(route=family, mode=z.get('mode',''), stages=z.get('stages',''),
                proof=proof if ok else 'FAILED', width=z.get('width',''),
                logged_wall_s=z.get('wall',''), logged_rss_KiB=z.get('rss_kib',''))


def inputs(base):
    groups = {}
    for group, filename in (('ordinary',base.parent/'profiles.csv'), ('stress',base/'stress.csv')):
        groups[group] = indexed(rows(filename), lambda r:int(r['point'])) if filename.exists() else {}
    return groups


def summarize(subset, group, family):
    r = dict(group=group, family=family, count=len(subset))
    for side in SIDES:
        r[side+'_version'] = subset[0][side+'_version']
    for k in SCORES+('delta1','delta2'):
        r[k] = sum(x[k] for x in subset)
    r.update(win=sum(x['delta']>0 for x in subset), tie=sum(x['delta']==0 for x in subset),
             loss=sum(x['delta']<0 for x in subset))
    covered = [x for x in subset if x['upper']!='']
    r['bound_cases'] = len(covered)
    r['bound_kind'] = 'unrefined_relaxation' if len(covered)==len(subset) else 'incomplete'
    for k in ('upper','gap','baseline_gap'):
        r[k] = sum(x[k] for x in covered) if len(covered)==len(subset) else ''
    for side in SIDES:
        pairs = [(x, side+str(i)) for x in subset for i in (1,2)]
        r[side+'_failures'] = sum(x[p+'_status']!='OK' for x,p in pairs)
        r[side+'_global_claims'] = sum(x[p+'_proof']=='GLOBAL_OPTIMUM' for x,p in pairs)
        r[side+'_cases_proven_both'] = sum(x[side+'_global_claims']==2 for x in subset)
        r[side+'_wall_max_s'] = max(x[p+'_wall_s'] for x,p in pairs)
        r[side+'_rss_max_KiB'] = max(x[p+'_rss_KiB'] for x,p in pairs)
    return r


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', nargs='?', type=Path, default=HOME/'results')
    parser.add_argument('--out', type=Path, help='default: parent of results')
    parser.add_argument('--baseline', default='V16e')
    parser.add_argument('--candidate', default='V17')
    parser.add_argument('--require-bounds', action='store_true')
    args = parser.parse_args()
    root = args.results.resolve()
    if not (root/'runs.csv').exists() and (root/'results/runs.csv').exists():
        root = root/'results'
    out = args.out or root.parent
    meta = json.loads((root/'meta.json').read_text())
    total = json.loads((root/'summary.json').read_text())
    original = rows(root/'runs.csv')
    runs = indexed(original, lambda x:(x['case'], x['version'], int(x['round'])))
    paired = indexed(rows(root/'cases.csv'), lambda x:x['case'])
    names = sorted(meta['names'])
    expected = {(case,v,t) for case in names for v in SIDES for t in (1,2)}
    ensure(set(runs)==expected and set(paired)==set(names), 'incomplete or extra paired records')
    ensure(dict(Counter(r['status'] for r in original))==total['status'], 'status mismatch')
    ensure(max(D(r['wall']) for r in original)==D(str(total['max_wall'])), 'max wall mismatch')
    ensure(max(int(r['rss']) for r in original)==int(total['max_rss']), 'max RSS mismatch')
    path = root/'gaps.csv'
    bounds = indexed(rows(path), lambda x:x['case']) if path.exists() else {}
    ensure(set(bounds)<=set(names), 'unknown case in gaps.csv')
    if args.require_bounds:
        ensure(set(bounds)==set(names), 'missing bounds')
    profiles = inputs(root.parent)
    data = []
    for i,name in enumerate(names):
        panel,sep,num = name.partition('/')
        group = panel if sep else 'S03'
        collection = 'stress' if group.startswith('stress') else group
        profile = profiles.get(collection,{}).get(int(num),{}) if num.isdecimal() else {}
        family = profile.get('mode') or profile.get('family') or 'unspecified'
        a = dict(case=name,group=group,n=profile.get('n',''),family=family,
                 baseline_version=args.baseline,candidate_version=args.candidate)
        log = {}
        for side in SIDES:
            for rd in (1,2):
                r = runs[name,side,rd]
                p = side+str(rd)
                ok = r['status']=='OK'
                score = D(r['points']) if ok else D(0)
                ensure(score==D(paired[name][p]), f'{name}: {p} official score mismatch')
                ensure(int(r['seed'])==meta['seeds'][rd-1], f'{name}: seed mismatch')
                ensure(int(r['cpu'])==meta['cpus'][i%len(meta['cpus'])], f'{name}: CPU mismatch')
                ensure(not ok or (int(r['exit'])==0 and D(r['wall'])<=D(str(meta['limit']))
                                  and int(r['rss'])<=int(meta['memory'])), f'{name}: inconsistent success')
                a[p] = score
                err = root/'runs'/f'{i:03d}-{rd}-{side}.err'
                diag = diagnostic(err, ok)
                diag.update(status=r['status'], exit=r['exit'], wall_s=D(r['wall']),
                            rss_KiB=int(r['rss']), seed=r['seed'], cpu=r['cpu'], order=r['order'])
                log.update({p+'_'+k:v for k,v in diag.items()})
            a[side] = (a[side+'1']+a[side+'2'])/2
            ensure({log[side+str(j)+'_order'] for j in (1,2)}=={'1','2'}, f'{name}: order not reversed')
            for k in ('wall_s','rss_KiB'):
                log[side+'_max_'+k] = max(log[side+str(j)+'_'+k] for j in (1,2))
            log[side+'_global_claims'] = sum(log[side+str(j)+'_proof']=='GLOBAL_OPTIMUM' for j in (1,2))
        for t in ('','1','2'):
            a['delta'+t] = a['candidate'+t]-a['baseline'+t]
            if t:
                ensure(log['baseline'+t+'_order']!=log['candidate'+t+'_order'], f'{name}: repeated order')
        ensure(all(a[k]==D(paired[name][k]) for k in SCORES), f'{name}: paired totals mismatch')
        a.update(upper='',gap='',baseline_gap='',cert='',bound_kind='unavailable')
        if name in bounds:
            bound = bounds[name]
            ensure(all(a[k]==D(bound[k]) for k in SCORES), f'{name}: stale gaps.csv')
            u = D(bound['upper'])
            ensure(u+EPS>=max(a[v+str(t)] for v in SIDES for t in (1,2)), f'{name}: upper below score')
            ensure(abs(u-a['candidate']-D(bound['gap']))<=EPS, f'{name}: gap inconsistent')
            a.update(upper=u,gap=u-a['candidate'],baseline_gap=u-a['baseline'],
                     cert=bound['cert'],bound_kind='trivial_relaxation' if bound['cert']=='trivial'
                     else 'unrefined_relaxation')
        a.update(log)
        data.append(a)
    groups = []
    for group in sorted({x['group'] for x in data}):
        section = [x for x in data if x['group']==group]
        summary = summarize(section,group,'all')
        ensure(all(summary[k]==D(total[group][k]) for k in SCORES), f'{group}: total mismatch')
        print(group,args.baseline,summary['baseline'],args.candidate,summary['candidate'],
              'delta',summary['delta'],'unrefined_upper',summary['upper'],'gap',summary['gap'],
              'proof_claims',summary['candidate_global_claims'])
        groups.append(summary)
        for family in sorted({x['family'] for x in section}):
            groups.append(summarize([x for x in section if x['family']==family],group,family))
    failures = [r for r in original if r['status']!='OK']
    out.mkdir(parents=True, exist_ok=True)
    write(out/'by_case.csv',data)
    write(out/'by_family.csv',groups)
    write(out/'failures.csv',failures,original[0].keys())
    print('runs',len(original),'failures',len(failures),'bounds',len(bounds),'cases',len(data))


if __name__=='__main__':
    main()
