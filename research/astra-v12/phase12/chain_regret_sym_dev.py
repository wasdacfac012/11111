#!/usr/bin/env python3
"""Diagnostic on all existing development cases with a baseline witness."""
import csv,time,subprocess,concurrent.futures,statistics
from pathlib import Path
BASE=Path(__file__).resolve().parent
inputs=sorted((BASE/"dev"/"inputs").glob("*.in"))
headers="n chains LB witness_bill witness base_ub suffix_ub sym_ub mu0 mu1 mu2 sumE_old sumE_sym time_chain time_suffix time_sym_extra time_match time_total multiplier_count".split()
def run(inp):
    witness=BASE/"dev_baseline"/"r1"/(inp.stem+".baseline.out")
    if not witness.exists():return dict(case=inp.stem,status="missing_witness")
    typ=BASE/"dev_baseline"/"r1"/(inp.stem+".baseline.class")
    try:
        p=subprocess.run([str(BASE/"bin"/"chain_regret_sym_bound"),str(witness)],input=inp.read_bytes(),
            capture_output=True,timeout=18)
        if p.returncode:return dict(case=inp.stem,status="rejected",error=p.stderr.decode())
        v=p.stdout.decode().strip().split(",")
        assert len(v)==len(headers)
        return dict(case=inp.stem,status="OK",profile=typ.read_text().strip() if typ.exists() else "",**dict(zip(headers,v)))
    except subprocess.TimeoutExpired:return dict(case=inp.stem,status="timeout")
st=time.time();rows=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    for r in ex.map(run,inputs):
        rows.append(r)
        print(r["case"],r["status"],r.get("n",""),r.get("chains",""),r.get("suffix_ub",""),r.get("sym_ub",""),r.get("time_total",""),flush=True)
with (BASE/"chain_regret_sym_dev.csv").open("w")as f:
    wr=csv.DictWriter(f,["case","status","profile"]+headers+["error"]);wr.writeheader();wr.writerows(rows)
rr=[r for r in rows if r["status"]=="OK"]
for k,sub in [("all",rr),("k=1",[r for r in rr if int(r["chains"])==1]),
    ("2-16",[r for r in rr if 2<=int(r["chains"])<=16]),
    ("17+",[r for r in rr if int(r["chains"])>16]),
    ("n>=250",[r for r in rr if int(r["n"])>=250])]:
    if not sub:continue
    print(k,len(sub),"avg gaps",
      *[statistics.mean(float(r[a])-float(r["witness"])for r in sub)for a in ("base_ub","suffix_ub","sym_ub")],
      "min",statistics.mean(min(float(r["suffix_ub"]),float(r["sym_ub"]))-float(r["witness"])for r in sub),
      "sym better",sum(float(r["sym_ub"])<float(r["suffix_ub"])for r in sub),
      "sym worse",sum(float(r["sym_ub"])>float(r["suffix_ub"])for r in sub),
      "times",*[statistics.median(float(r[a])for r in sub)for a in ("time_suffix","time_sym_extra","time_total")])
print("elapsed",time.time()-st)
