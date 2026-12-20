#!/usr/bin/env python3
"""Static, path-independent check of this handoff. Does not invoke solvers.
Run from any working directory. No archive files are overwritten.
"""
from pathlib import Path
import collections, csv, hashlib, json, re, zipfile
P=Path(__file__).resolve().parent
R=P.parent
OLDROOT=Path('/workspace/scratch/ccb9fc102510')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_text())
def rows(p):return list(csv.DictReader(Path(p).open()))
def remap(p):return R/Path(p).relative_to(OLDROOT)
def check(cond,label):
    if not cond:raise AssertionError(label)
def main():
    bundle=load(P/'blind/freezes.json')
    for name in ('A','B'):
        f=load(P/f'freeze_{name}.json')
        check(f in bundle,f'freeze {name} not in bundle')
        for typ in ('binaries','sources'):
            for k,v in f[typ].items():check(sha(remap(k))==v,k)
        for k,p in [('case_generation_sha',P/'make_bench_data.py'),('original_generator_sha',R/'old/Astra_V11_samples.py'),('harness_sha',P/'benchmark.py')]:
            check(sha(p)==f[k],k)
        for k in f['sources']:
            path=remap(k)
            if f'frozen{name}' in path.parts:
                for dep in re.findall(r'^#\s*include\s*"([^"]+)"',path.read_text(),flags=re.M):
                    q=(path.parent/dep).resolve()
                    source_names={remap(n).resolve() for n in f['sources']}
                    check(q in source_names,f'undeclared include {path}:{dep}')
        print(f'freeze {name}: {len(f["sources"])} sources, {len(f["binaries"])} binaries, script hashes, local include closure OK')
    commitment=(P/'blind_seed_commit.txt').read_text().strip().split()[-1]
    key=bytes.fromhex((P/'blind/blind_seed_revealed.txt').read_text().strip())
    check(hashlib.sha256(key).hexdigest()==commitment,'blind seed commitment')
    sets={}
    for folder,number in [('dev',35),('historical',28),('blind',37)]:
        p=P/folder;m=rows(p/'manifest.csv')
        check(len(m)==number and len(set(x['case'] for x in m))==number,folder)
        for x in m:
            check(sha(p/'inputs'/f'{x["case"]}.in')==x['sha256'],x['case']+' input')
            check(sha(p/'witnesses'/f'{x["case"]}.out')==x['witness_sha256'],x['case']+' witness')
        sets[folder]={x['case']:x for x in m}
        print(f'{folder}: {number} unique cases, input and witness hashes OK')
    for d,s in [('formal_A','blind'),('formal_B','blind'),('historical_A','historical')]:
        p=P/d;x=rows(p/'runs.csv');m=sets[s];conf=load(p/'config.json')
        check(conf['manifest_sha']==sha(P/s/'manifest.csv'),d+' manifest hash')
        check(conf['rounds']==2 and conf['workers']==4 and conf['external']==4.30 and conf['internal']==4.12,d+' config')
        expected={(c,str(r),z) for c in m for r in (1,2) for z in ('baseline','candidate')}
        actual={(v['case'],v['round'],v['solver']) for v in x}
        check(expected==actual and len(expected)==len(x),d+' runs')
        pairs={}
        for v in x:
            q=p/f'r{v["round"]}'/f'{v["case"]}.{v["solver"]}'
            out=Path(str(q)+'.out');err=Path(str(q)+'.err')
            check(sha(out)==v['out_sha256'] and err.is_file(),str(q))
            if v['status']=='OK':
                check(float(v['wall_s'])<=4.30 and int(v['rss_kib'])<=262144 and int(v['returncode'])==0,v['case']+' limits')
            else:check(float(v['score'])==0.,v['case']+' failure score')
            check(int(v['seed'])==conf['seeds'][int(v['round'])-1],v['case']+' seed')
            pairs[(v['case'],v['round'],v['solver'])]=v
        for c in m:
            for z in ('baseline','candidate'):
                check(int(pairs[(c,'1',z)]['run_order'])+int(pairs[(c,'2',z)]['run_order'])==3,c+' order')
        comp=rows(p/'comparison.csv')
        check(len(comp)==len(m) and {v['case'] for v in comp}==set(m),d+' comparison')
        for v in comp:
            c=v['case'];check(v['sha256']==m[c]['sha256'],c+' comparison hash')
            for z in ('baseline','candidate'):
                mean=sum(float(pairs[(c,str(r),z)]['score']) for r in (1,2))/2
                check(abs(mean-float(v[z+'_mean']))<1e-9,c+' mean')
            check(abs(float(v['candidate_mean'])-float(v['baseline_mean'])-float(v['delta']))<1e-9,c+' delta')
        stats=collections.Counter(v['status'] for v in x)
        print(f'{d}: {len(x)} run records, stdout+stderr present, stdout hashes, order, seeds, per-case means & failure rule OK; {dict(stats)}')
    ub=rows(P/'formal_bounds/bounds.csv')
    check(len(ub)==37 and {v['case'] for v in ub}==set(sets['blind']),'bounds coverage')
    check(all(r['certified']=='True' and float(r['upper'])+5e-9>=float(r['best_legal']) for r in ub),'bound/anchor')
    print(f'formal_bounds: {len(ub)} recorded certificates, upper>=recorded feasible scores (static numeric check only)')
    for f,h in [('baseline_jizhun_M04.cpp','40483822cd924e679ed1ee88d941fd8536d1d5e7'),('baseline_Astra_V10.cpp','385db5182e187a07703a10837c6d0993ea8002d2'),('baseline_Astra_V47_reference.cpp','431a806a8dc2c0afa2442f83dbf67f4e8e307cd8')]:
        b=(P/f).read_bytes();g=hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
        check(g==h,f+' git blob');print(f'{f}: original git blob hash OK')
    zips=list((R/'upload').glob('*.zip'))
    if zips:
        check(len(zips)==1,'expected one original ZIP')
        n=0
        with zipfile.ZipFile(zips[0]) as z:
            for a in z.infolist():
                if a.is_dir():continue
                p=R/'old'/Path(a.filename).name
                check(p.is_file() and p.read_bytes()==z.read(a),f'original ZIP entry {a.filename}')
                n+=1
        print(f'original ZIP: {n} old files byte-identical')
    else:print('original ZIP omitted: original ZIP byte-check skipped; frozen old source hashes checked above')
    print('PASS: static handoff integrity. This is not rerunning solvers or mathematical certificate proofs.')
if __name__=='__main__':main()
