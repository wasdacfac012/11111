#!/usr/bin/env python3
"""Independent rank-hull verifier runner. Run only after shared blind tests."""
from pathlib import Path
import csv,sys,subprocess,time
from small_exact import mk,encode
BASE=Path(__file__).resolve().parent
exe=BASE/"bin"/"chain_rank_check"
# All original Decimal-oracle instances and fresh random cases (n<=8).
old=sorted((BASE/"small_exact"/"inputs").glob("*.in"))
new_cases=int(sys.argv[1]) if len(sys.argv)>1 else 210
data=[(p.stem,p.read_bytes())for p in old]
fresh_dir=BASE/"chain_rank_fresh_inputs";fresh_dir.mkdir(exist_ok=True)
for k in range(new_cases):
    p,_=mk(28397125+k)
    inp=encode(p);name=f"R{k:03}"
    (fresh_dir/(name+".in")).write_bytes(inp);data.append((name,inp))
header=["perm","valid","budget_feasible","slot_checks","arc_checks","slot_strict","arc_strict","exact_prefix","earlier_prefix","sumE","sumRankInterval","sumRankExact","sumTrue"]
rows=[];st=time.time()
for k,(name,inp) in enumerate(data):
    z=subprocess.run([str(exe),"instance"],input=inp,capture_output=True,check=True,timeout=20)
    vals=z.stdout.decode().strip().split(",")
    assert len(vals)==len(header)
    rows.append(dict(case=name,**dict(zip(header,vals))))
    if (k+1)%40==0:print("PASS",k+1,"elapsed",time.time()-st,flush=True)
with (BASE/"chain_rank_check.csv").open("w")as f:
    wr=csv.DictWriter(f,["case"]+header);wr.writeheader();wr.writerows(rows)
from decimal import Decimal
s={h:sum(Decimal(x[h])for x in rows)for h in header}
print("PASS",len(rows),s,"elapsed",time.time()-st)
