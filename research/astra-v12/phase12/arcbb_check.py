#!/usr/bin/env python3
"""Cross-check arbitrary-arc/forced-block B&B vs prefix on existing decimal oracle."""
import csv,sys,subprocess,statistics,time
from pathlib import Path
from decimal import Decimal
from benchmark import read_problem,score_order
BASE=Path(__file__).resolve().parent
src=BASE/"small_exact"
exe=BASE/"bin"/"arcbb"
rows=[]
with (src/"results.csv").open() as f: oracle=list(csv.DictReader(f))
fit=int(sys.argv[1]) if len(sys.argv)>1 else 0
modes=sys.argv[2:] or ["arc","prefix","arc_nodp"]
start=time.time()
for z in oracle:
    case=z["case"];inp=src/"inputs"/(case+".in")
    p=read_problem(str(inp));data=inp.read_bytes()
    opt=Decimal(z["opt_score"])
    for mode in modes:
        cp=subprocess.run([str(exe),mode,"200000","3.5",str(fit)],input=data,
                      capture_output=True,check=True,timeout=5)
        lines=cp.stdout.decode().splitlines()
        r=dict(x.split("=",1) for x in lines[0].split())
        sol=[int(v)-1 for v in lines[1].split()]
        assert r["completed"]=="1",(case,mode,r)
        actual=score_order(p,sol,exact=True)
        assert abs(actual["score"]-opt)<Decimal("0.000000000001"),(case,mode,opt,actual)
        assert Decimal(r["lower"])/10**10<=opt<=Decimal(r["upper"])/10**10,(case,mode,r,opt)
        r.update(case=case,fit=fit,opt_score=str(opt),actual_score=str(actual["score"]))
        rows.append(r)
    if len(rows)//len(modes)%14==0:print("pass",len(rows)//len(modes),"elapsed",time.time()-start,flush=True)
fn=BASE/f"arcbb_exact_fit{fit}.csv"
with fn.open("w") as f:
    wr=csv.DictWriter(f,rows[0]);wr.writeheader();wr.writerows(rows)
for mode in modes:
    rr=[r for r in rows if r["mode"]==mode]
    print(mode,"cases",len(rr),"total_nodes",sum(int(r["nodes"])for r in rr),
      "max_nodes",max(int(r["nodes"]) for r in rr),
      "median_nodes",statistics.median(int(r["nodes"])for r in rr),
      "slot_tightened",sum(int(r["slotTightened"])for r in rr),
      "budget_pruned",sum(int(r["budget"])for r in rr),
      "max_cert_width",max(int(r["upper"])-int(r["lower"])for r in rr),"PASS")
print("csv",fn,"elapsed",time.time()-start)
