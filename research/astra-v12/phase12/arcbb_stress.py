#!/usr/bin/env python3
from pathlib import Path
from random import Random
from decimal import Decimal
import subprocess,csv,time,statistics,sys
from benchmark import Problem,read_problem,score_order
from small_exact import encode
BASE=Path(__file__).resolve().parent
dest=BASE/"arcbb_stress"
(dest/"inputs").mkdir(parents=True,exist_ok=True)
def make(k):
    r=Random(19283741+931*k)
    typ=["free","tight","window","dense","flat","corr"][k%6]
    n=9+(k//6)%3 if typ in ("free","tight") else 10+(k//6)%5
    if typ in ("free","tight"):n=min(n,10)
    witness=r.sample(range(n),n)
    pos={i:j for j,i in enumerate(witness)}
    q=[r.randrange(100001)for i in range(n)]
    o=[r.randrange(50001)for i in range(n)]
    p=[r.randrange(1,10001)for i in range(n)]
    f=[r.randrange(1,10001)for i in range(n)]
    if typ=="flat":o=[p0*4 for p0 in p]
    g=[[0 if i==j else r.randrange(100001)for j in range(n)]for i in range(n)]
    risk=[[0 if i==j else (g[i][j]//100 if typ=="corr" else r.randrange(1001))for j in range(n)]for i in range(n)]
    prob={"free":0,"tight":0,"window":.03,"dense":.27,"flat":.04,"corr":.08}[typ]
    ed=[(i,j)for i in range(n)for j in range(n)if pos[i]<pos[j] and r.random()<prob]
    if typ in ("free","tight"):win=[(0,n-1)]*n
    else:
        w=max(2,round(n*.42))
        win=[]
        for i in range(n):
            l=max(0,pos[i]-r.randrange(w+1));h=min(n-1,l+w)
            win.append((l,max(h,pos[i])))
    initial=r.randrange(1000,200001)
    bill=initial*sum(p)+sum(a*b for a,b in zip(o,f))+sum(o[a]*p[b]for k,a in enumerate(witness)for b in witness[k+1:])
    B=bill if typ in ("tight","dense") else bill*(15 if typ=="free" else 11)//10
    return Problem(n,initial,B,q,o,p,f,g,risk,ed,win),typ
modes=sys.argv[1:] or ["arc","prefix","arc_nodp"]
rows=[]
for k in range(24):
    p,typ=make(k)
    path=dest/"inputs"/f"X{k:03}.in";path.write_bytes(encode(p));assert read_problem(str(path))==p
    data=path.read_bytes()
    br=subprocess.run([str(BASE/"bin"/"arcbb_brute"),"4"],input=data,capture_output=True,check=True,timeout=6)
    raw=br.stdout.decode().splitlines();bscore,leaves,bnodes,bcompleted,bG,bR,bC=raw[0].split()
    opt=score_order(p,[int(v)-1 for v in raw[1].split()],exact=True)
    assert opt["cost"]==int(bC)
    for mode in modes:
        cp=subprocess.run([str(BASE/"bin"/"arcbb"),mode,"1000000","3.5","25"],input=data,capture_output=True,check=True,timeout=6)
        lines=cp.stdout.decode().splitlines();z=dict(a.split("=",1)for a in lines[0].split())
        actual=score_order(p,[int(v)-1 for v in lines[1].split()],exact=True)
        if bcompleted=="1" and z["completed"]=="1":assert abs(actual["score"]-opt["score"])<Decimal("1e-11"),(k,mode,z,opt)
        if bcompleted=="1":assert Decimal(z["upper"])/10**10>=opt["score"],(k,mode,z,opt)
        z.update(case=f"X{k:03}",typ=typ,brute_complete=bcompleted,brute_score=str(opt["score"]),brute_nodes=bnodes,brute_leaves=leaves,actual_score=str(actual["score"]))
        rows.append(z)
    print(k,typ,p.n,"brute",bcompleted,bnodes,"B&B",[(z["mode"],z["nodes"],z["completed"])for z in rows[-len(modes):]],flush=True)
with (BASE/"arcbb_stress.csv").open("w")as f:
    wr=csv.DictWriter(f,rows[0]);wr.writeheader();wr.writerows(rows)
for mode in modes:
    rr=[z for z in rows if z["mode"]==mode]
    print(mode,"completed",sum(int(z["completed"])for z in rr),"/",len(rr),"nodes",sum(int(z["nodes"])for z in rr),"max",max(int(z["nodes"])for z in rr),"slot_tightened",sum(int(z["slotTightened"])for z in rr),"time",sum(float(z["time"])for z in rr))
