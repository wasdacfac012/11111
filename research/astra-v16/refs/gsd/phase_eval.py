"""Offline diagnostic. Arguments: phase executable, reduced_connectivity, inputs, scorer."""
from pathlib import Path
import tempfile,csv,subprocess as sp,sys,hashlib,json
exe,root,inputs,scorer=map(lambda s:Path(s).resolve(),sys.argv[1:])
idx=json.loads((root/'matrices/inputs.json').read_text())
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow('case sync arc_priority mean_abs_rank_error status score common_arcs witness_score'.split())
for case in sorted(idx):
    base=root/'matrices'/case
    path=inputs/(case+'.in')
    if hashlib.sha256(path.read_bytes()).hexdigest()!=idx[case]['instances_sha256']:raise ValueError('instance hash')
    with tempfile.TemporaryDirectory() as work:
        prefix=Path(work)/'candidate'
        # Solver does not read the witness permutation.
        sp.run([exe,base.with_suffix('.rc'),prefix],stdin=path.open('rb'),check=True,cwd=work)
        raw=base.with_suffix('.witness').read_bytes()
        if hashlib.sha256(raw).hexdigest()!=idx[case]['witness_sha256']:raise ValueError('witness hash')
        gold=list(map(int,raw.split()))
        arcs=set(zip(gold,gold[1:]))
        for sync in range(2):
            pos=list(map(int,prefix.with_suffix(f'.{sync}.pos').read_text().split()))
            assert sorted(pos)==list(range(len(gold)))
            err=sum(abs(pos[j-1]-i) for i,j in enumerate(gold))/len(gold)
            for active in range(2):
                f=prefix.with_suffix(f'.{sync}{active}.out')
                points='0';status='missing';hit=0
                if f.exists():
                    seq=list(map(int,f.read_text().split()))
                    verdict=sp.run([scorer,path,f],capture_output=True,text=True)
                    if verdict.returncode:raise ValueError(verdict.stdout)
                    points=verdict.stdout.split('points: ')[1].strip()
                    hit=len(arcs.intersection(zip(seq,seq[1:])))
                    status='OK'
                w.writerow([case,sync,active,f'{err:.4f}',status,points,hit,idx[case]['scorer_points']])
