#!/usr/bin/env python3
"""Independent post-run audit of the third precommitted V14c fused suite.
No execution of any solver, no rewriting frozen inputs or original results.
"""
from pathlib import Path
from decimal import Decimal, localcontext
from collections import Counter,defaultdict
import csv,hashlib,json,math,os,re,statistics
P=Path(__file__).resolve().parent;ROOT=P.parent.parent;D=P/'blind';F=P/'formal'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def readcsv(p):
    with Path(p).open()as f:return list(csv.DictReader(f))
def writecsv(p,rows):
    if not rows:return
    cols=list(dict.fromkeys(k for row in rows for k in row))
    with Path(p).open('x',newline='')as f:
        w=csv.DictWriter(f,cols,lineterminator='\n');w.writeheader();w.writerows(rows)
def dump(p,j):
    with Path(p).open('x')as f:json.dump(j,f,indent=2,ensure_ascii=False);f.write('\n')
def near(a,b,tol=5.1e-10):return abs(float(a)-float(b))<=tol
def problem(p):
    f=iter(Path(p).read_bytes().split())
    def i():return int(next(f))
    def m():
        z=next(f);a,_,b=z.partition(b'.')
        assert len(b)<=3
        return int(a or b'0')*1000+int((b+b'000')[:3])
    n,L,B=i(),i(),i()
    Q=[];o=[];pin=[];pout=[]
    for _ in range(n):Q.append(m());o.append(i());pin.append(i());pout.append(i())
    g=[[m()for _ in range(n)]for _ in range(n)]
    r=[[m()for _ in range(n)]for _ in range(n)]
    ed=[(i()-1,i()-1)for _ in range(i())]
    win=[(i()-1,i()-1)for _ in range(n)]
    assert next(f,None)is None
    return n,L,B,Q,o,pin,pout,g,r,ed,win
def path_score(pr,p):
    n,L,B,Q,o,pin,pout,g,r,ed,win=pr
    tokens=Path(p).read_bytes().split()
    assert len(tokens)==n and all(x.isdigit()and len(x)<=10 for x in tokens)
    seq=[int(x)-1 for x in tokens]
    assert set(seq)==set(range(n))
    at=[None]*n
    cost=0;context=L;G=R=0
    for t,j in enumerate(seq):
        at[j]=t
        assert win[j][0]<=t<=win[j][1]
        cost+=context*pin[j]+o[j]*pout[j];context+=o[j]
        if t:G+=g[seq[t-1]][j];R+=r[seq[t-1]][j]
    assert all(at[i]<at[j]for i,j in ed)
    assert cost<=B
    den=sum(Q)+100000*(n-1)
    with localcontext()as c:
        c.prec=100
        quality=Decimal(sum(Q)+G)/den if den else Decimal(1)
        score=Decimal(100)*quality*(-Decimal(cost)/B-Decimal(R)/500000).exp()
    return dict(score_decimal=str(score),cost=cost,gain_milli=G,risk_milli=R)
def final_json(e):
    ret=[]
    for ln in e.splitlines():
        if not ln.lstrip().startswith('{'):continue
        try:x=json.loads(ln)
        except json.JSONDecodeError:continue
        if isinstance(x,dict)and 'proof'in x:ret.append(x)
    return ret
def main():
    if not (F/'summary.json').is_file():raise RuntimeError('Formal run has not completed; audit must wait')
    for x in ('audit_final.json','audit_records.csv','audit_modes.csv','audit_proofs.csv'):
        if (P/x).exists():raise FileExistsError(P/x)
    freeze=json.loads((P/'freeze.json').read_text());fh=sha(P/'freeze.json')
    assert (D/'freeze.json').read_bytes()==(P/'freeze.json').read_bytes()
    for tag in ('sources','binaries'):
        for path,h in freeze[tag].items():
            assert sha(path)==h,(tag,path)
    seed=hashlib.sha256(bytes.fromhex((D/'blind_seed_revealed.txt').read_text().strip())).hexdigest()
    assert seed==freeze['blind_seed_commitment']==(P/'blind_seed_commitment.txt').read_text().strip()
    cfg=json.loads((F/'config.json').read_text())
    assert freeze['workers']==cfg['workers']==4 and freeze['cpus']==cfg['cpus']==[0,1,4,5]
    assert freeze['seeds']==cfg['seeds']==[15076213,21845899]
    assert freeze['rounds']==cfg['rounds']==2 and freeze['internal']==cfg['internal']==4.12
    assert freeze['external']==cfg['external']==4.30 and freeze['as_limit']==cfg['as_limit']==268435456
    assert cfg['formal'] is True and cfg['selection'] is None
    assert cfg['manifest_sha']==sha(D/'manifest.csv')
    assert cfg['solvers']==freeze['solvers']
    for path,h in cfg['binaries'].items():assert freeze['binaries'][path]==h
    # Freeze -> generation -> witness validation -> rounds; chronology comes
    # from original append-only experiment output, not from inference on scores.
    log=(P/'experiment.log').read_text()
    events=[
        'New blind seed committed: '+seed,
        'Frozen phase14/fusion/freeze.json '+fh,
        'phase14/fusion/blind 36 manifest_sha256 '+cfg['manifest_sha'],
        'Generation finished: candidate freeze preserved '+fh,
        'All 36 witnesses pass score/constraint audit.',
        'round 1 CF-01',
        'round 2 CF-01',
    ]
    idx=[log.index(x)for x in events]
    assert idx==sorted(idx)and len(set(idx))==len(idx)
    meta={r['case']:r for r in readcsv(D/'manifest.csv')}
    assert Counter(r['role']for r in meta.values())=={'blind-chains':12,'blind-ordinary':24}
    hashes={r['sha256']for r in meta.values()};assert len(hashes)==36
    disjoint=json.loads((D/'disjointness_audit.json').read_text());assert disjoint['overlaps']==0
    for m,x in disjoint['prior_manifests'].items():
        path=ROOT/m;assert sha(path)==x['sha256']
        assert hashes.isdisjoint(r.get('sha256','')for r in readcsv(path))
    assert {'phase14/benchmark/blind/manifest.csv','phase14/tide/blind/manifest.csv'}<=set(disjoint['prior_manifests'])
    rows=readcsv(F/'runs.csv');assert len(rows)==168
    assert [int(r['round'])for r in rows]==[1]*84+[2]*84
    lookup={}
    for r in rows:
        c=r['case'];i=int(r['round']);s=r['solver']
        k=c,i,s;assert k not in lookup
        assert r['role']==meta[c]['role']and r['n']==meta[c]['n']
        assert r['seed']==str(freeze['seeds'][i-1])
        assert s in freeze['case_roles'][r['role']]
        lookup[k]=r
    for m_no,(c,m)in enumerate(meta.items()):
        tags=freeze['case_roles'][m['role']]
        for i in (1,2):
            assert {s for cc,j,s in lookup if cc==c and j==i}==set(tags)
            order=list(tags)
            if (int(hashlib.sha256(c.encode()).hexdigest()[:8],16)+i)%2:order.reverse()
            for ordinal,s in enumerate(order,1):
                r=lookup[c,i,s]
                assert int(r['run_order'])==ordinal
                assert int(r['cpu'])==freeze['cpus'][m_no%4]
        for s in tags:assert sum(int(lookup[c,i,s]['run_order'])for i in (1,2))==len(tags)+1
    # Score verification independent of original harness and of solver output.
    audited=[];proofs=[];modes=[]
    for c,m in meta.items():
        inp=D/'inputs'/f'{c}.in';wit=D/'witnesses'/f'{c}.out'
        assert sha(inp)==m['sha256']and sha(wit)==m['witness_sha256']
        pr=problem(inp);w=path_score(pr,wit);assert w['cost']==int(m['witness_cost'])
        observed=max(float(r['score'])for (cc,_,_),r in lookup.items()if cc==c)
        for i in (1,2):
            for s in freeze['case_roles'][m['role']]:
                r=lookup[c,i,s]
                out=F/f'r{i}'/f'{c}.{s}.out';err=F/f'r{i}'/f'{c}.{s}.err'
                out_hash=sha(out)if out.exists()else ''
                assert out_hash==r['out_sha256']
                z=dict(case=c,round=i,solver=s,status=r['status'],run_order=int(r['run_order']),cpu=int(r['cpu']),
                       output_sha256=out_hash,wall_s=float(r['wall_s']),cpu_s=float(r['cpu_s']),rss_kib=int(r['rss_kib']),score=float(r['score']))
                if r['status']=='OK':
                    assert int(r['returncode'])==0 and z['wall_s']<=4.30 and z['rss_kib']<=262144
                    e=path_score(pr,out);assert near(e['score_decimal'],r['score'])
                    assert near(e['score_decimal'],r['decimal_score_60digit'])
                    for name in ('cost','gain_milli','risk_milli'):assert e[name]==int(r[name])
                    z.update(e)
                else:assert float(r['score'])==0
                audited.append(z)
                text=err.read_text(errors='replace')if err.exists()else ''
                js=final_json(text)
                if s in ('candidate','v13')and r['status']=='OK':
                    assert len(js)==1,(c,i,s,len(js))
                for j in js:
                    a=j|dict(case=c,round=i,solver=s,solver_status=r['status'],actual_score=float(r['score']),
                             best_legal_observed=observed)
                    a['upper_conflict']=('score_upper'in j and float(j['score_upper'])<observed-5e-9)
                    a['own_interval_conflict']=('score_upper'in j and (float(j['score_upper'])+5e-9<float(r['score'])or float(j.get('score_lo',0))>float(r['score'])+5e-9))
                    a['exact_claim_below_best']=(j.get('global_exact')is True and float(r['score'])<observed-5e-9)
                    a['claimed_score_mismatch']=('score'in j and not near(j['score'],r['score']))
                    proofs.append(a)
                if s=='candidate':
                    j=js[-1]if js else{}
                    t=[dict(passes=int(a),calls=int(b),leaves=int(cn),complete=int(d))for a,b,cn,d in re.findall(r'^Tangent passes=(\d+) calls=(\d+) leaves=(\d+) complete=(\d+)',text,re.M)]
                    x=[dict(progress=int(a),states=int(b))for a,b in re.findall(r'^single exact validated progress=(\d+) states=(\d+)',text,re.M)]
                    mode=j.get('mode','missing');width=j.get('width')
                    branch=re.findall(r'^fused branch=(\w+)',text,re.M)
                    if r['status']=='OK':assert len(branch)==1,(c,i,branch)
                    branch=branch[-1]if branch else ''
                    if mode=='exact':
                        family='exact_with_tangent_complete' if any(a['complete']for a in t)else 'exact_other_or_tangent_incomplete'
                    elif mode=='mature':
                        family='mature_width_gt16' if width is not None and width>16 else ('mature_with_logged_tangent' if t else 'mature_possible_initial_probe')
                    else:family=mode
                    base=lookup[c,i,'baseline']
                    selected_match=branch==base['program']
                    v13=lookup.get((c,i,'v13'))
                    modes.append(dict(case=c,role=m['role'],round=i,mode=mode,family=family,width=width,
                                      tangent_passes=sum(a['passes']for a in t),tangent_calls=sum(a['calls']for a in t),
                                      tangent_leaves=sum(a['leaves']for a in t),tangent_complete=any(a['complete']for a in t),
                                      validated_exact_stage_count=len(x),global_exact=j.get('global_exact',False),
                                      selected_branch=branch,reference_branch=base['program'],branch_declared_match=selected_match,
                                      actual_score=float(r['score']),mixed_score=float(base['score']),delta_mixed=float(r['score'])-float(base['score']),
                                      delta_v13=float(r['score'])-float(v13['score'])if v13 else '',status=r['status']))
    # Recompute paired means and summary; verify originals without rewriting.
    comp={r['case']:r for r in readcsv(F/'comparison.csv')}
    assert set(comp)==set(meta)
    for c,m in meta.items():
        tags=freeze['case_roles'][m['role']]
        mean={s:statistics.mean(float(lookup[c,i,s]['score'])for i in (1,2))for s in tags}
        for s,v in mean.items():assert near(v,comp[c][s+'_mean'],1e-11)
        assert near(mean['candidate']-mean['baseline'],comp[c]['delta_vs_mixed'],1e-11)
        if 'v13'in tags:assert near(mean['candidate']-mean['v13'],comp[c]['delta_vs_v13'],1e-11)
    orig=json.loads((F/'summary.json').read_text())
    summaries={}
    for role in ('blind-chains','blind-ordinary','ALL'):
        cc=[c for c,m in meta.items()if role=='ALL'or m['role']==role]
        stats={}
        for s in ('baseline','candidate','v13'):
            use=[r for r in audited if r['solver']==s and r['case']in cc]
            if not use:continue
            total=sum(r['score']for r in use)/2
            o=orig[role]['solvers'][s]
            assert near(total,o['total'],5e-10)
            assert dict(Counter(r['status']for r in use))==o['status']
            for val,key in ((max(r['wall_s']for r in use),'max_wall_s'),(statistics.mean(r['cpu_s']for r in use),'mean_cpu_s'),(max(r['rss_kib']for r in use),'max_rss_kib')):
                assert near(val,o[key],1e-9)
            stats[s]=dict(total=total,run_count=len(use),statuses=dict(Counter(r['status']for r in use)),max_wall_s=max(r['wall_s']for r in use),max_rss_kib=max(r['rss_kib']for r in use),mean_cpu_s=statistics.mean(r['cpu_s']for r in use))
        for base,k in [('baseline','mixed'),('v13','V13')]:
            if base not in stats:continue
            ds=[float(comp[c]['delta_vs_mixed'if base=='baseline'else'delta_vs_v13'])for c in cc if comp[c].get('delta_vs_mixed'if base=='baseline'else'delta_vs_v13')]
            assert len(ds)==orig[role]['comparisons'][k]['cases']
            assert near(sum(ds),orig[role]['comparisons'][k]['delta'],5e-10)
            stats[f'delta_vs_{k}']=dict(delta=sum(ds),wins=sum(x>1e-8 for x in ds),ties=sum(abs(x)<=1e-8 for x in ds),losses=sum(x< -1e-8 for x in ds))
        summaries[role]=stats
    distribution={}
    for role in ('blind-chains','blind-ordinary'):
        cc=[c for c,m in meta.items()if m['role']==role]
        distribution[role]={}
        for s in ('candidate','v13'):
            ps=[r for r in proofs if r['solver']==s and r['case']in cc]
            if not ps:continue
            distribution[role][s]=dict(per_round={str(i):sum(r.get('global_exact')is True and r['solver_status']=='OK'and not r['exact_claim_below_best']for r in ps if r['round']==i)for i in (1,2)},
              both_rounds=[c for c in cc if sum(r.get('global_exact')is True and r['solver_status']=='OK'and not r['exact_claim_below_best']for r in ps if r['case']==c)==2],
              report_types=dict(Counter(r['proof']for r in ps)))
    attribution={}
    for role in ('blind-chains','blind-ordinary'):
        attribution[role]={}
        for m in modes:
            if m['role']!=role:continue
            t=attribution[role].setdefault(m['family'],{}).setdefault(str(m['round']),dict(cases=[],delta_mixed=0.,delta_v13=0.,tangent_completes=0,exact=0))
            t['cases'].append(m['case']);t['delta_mixed']+=m['delta_mixed']
            if m['delta_v13']!='':t['delta_v13']+=m['delta_v13']
            t['tangent_completes']+=int(m['tangent_complete']);t['exact']+=int(m['global_exact'])
    dispatch={}
    for role in ('blind-chains','blind-ordinary'):
        use=[m for m in modes if m['role']==role]
        dispatch[role]=dict(runs=len(use),matches=sum(m['branch_declared_match']for m in use),mismatches=[{k:m[k]for k in ('case','round','mode','width','selected_branch','reference_branch','delta_mixed')}for m in use if not m['branch_declared_match']],by_pair={})
        for r in use:
            pair=r['selected_branch']+' vs '+r['reference_branch']
            t=dispatch[role]['by_pair'].setdefault(pair,dict(runs=0,delta_sum=0.))
            t['runs']+=1;t['delta_sum']+=r['delta_mixed']
    report=dict(freeze_sha256=fh,manifest_sha256=cfg['manifest_sha'],seed_commitment=seed,
        immutable_sources=len(freeze['sources']),immutable_binaries=len(freeze['binaries']),prior_manifest_disjoint=len(disjoint['prior_manifests']),
        chronological_log_sequence_verified=True,all_168_grid_seed_cpu_order_verified=True,independent_decimal_and_integer_checks_verified=True,
        valid_runs=sum(r['status']=='OK'for r in audited),statuses=dict(Counter(r['status']for r in audited)),summaries=summaries,certificate_distribution=distribution,
        proof_records=len(proofs),upper_conflicts=sum(bool(r['upper_conflict'])for r in proofs),own_interval_conflicts=sum(bool(r['own_interval_conflict'])for r in proofs),exact_claim_below_best=sum(bool(r['exact_claim_below_best'])for r in proofs),
        claimed_score_mismatches=sum(bool(r['claimed_score_mismatch'])for r in proofs),attribution=attribution,dispatch=dispatch,
        notes=['Dispatch audit compares declared fused branch to the reference classifier program. Exact runs may not execute their declared mature branch. This is a declaration comparison, not a proof of identical implementation or scheduling.',
               'Certificate audit checks consistency only against observed legal solutions; Fused emits a final exact flag, not a numeric bound or an independently replayable full mathematical proof.',
               'Exact with completed tangent means that a completed tangent search is logged somewhere in that case, not that it is proven to be the only stage producing the final proof.',
               'Fused logs do not include mature same-run witness score; no causal rolling gain inferred solely from mode-specific paired deltas.',
               'Mature width >16 bypasses narrow probe gate. Mature width <=16 with no tangent record may have attempted a failed sparse graph build; logs do not establish it.',
               'This audit reads final results and does not update any original freeze, input, output, or formal result.'])
    writecsv(P/'audit_records.csv',audited);writecsv(P/'audit_proofs.csv',proofs);writecsv(P/'audit_modes.csv',modes)
    dump(P/'audit_final.json',report)
    print(json.dumps(report,indent=2,ensure_ascii=False))
if __name__=='__main__':main()
