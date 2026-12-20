#!/usr/bin/env python3
"""Fixed, candidate-independent second-model panel for CF 2291A.

These case families are stress hypotheses, not inferred Codeforces test profiles.
All templates construct a feasible witness, verify it via the unchanged scorer,
then discard it so the benchmark leaves only inputs.
"""
from pathlib import Path
import csv
import subprocess
import sys
import numpy as np

SEED = 957013641
MODES = (
    "narrow_dense",
    "staged",
    "near_budget",
    "contested_hubs",
    "gain_risk_conflict",
)

def build(point, n, mode, path):
    rng = np.random.Generator(np.random.PCG64([SEED, point]))
    p_in = rng.integers(70, 10001, size=n, dtype=np.int64)
    p_out = rng.integers(30, 10001, size=n, dtype=np.int64)
    length = rng.integers(0, 50001, size=n, dtype=np.int64)
    q = rng.integers(0, 100001, size=n, dtype=np.int64)
    initial = int(rng.integers(1, 200001))
    position = np.arange(n)
    if mode == "near_budget":
        # Smith ratio is a strong cost-only order; rational comparison is exact
        # here up to ties since allowed numerator/denominator are small.
        witness = np.argsort(length/p_in, kind="stable")
    else:
        witness = rng.permutation(n)
    inverse = np.argsort(witness)
    tokens = initial + np.cumsum(length[witness])[inverse] - length
    cost = int(np.dot(p_in, tokens) + np.dot(p_out, length))
    per_mille = {
        "narrow_dense": 1300, "staged": 1450, "near_budget": 1000,
        "contested_hubs": 1500, "gain_risk_conflict": 1700,
    }[mode]
    budget = (cost * per_mille + 999)//1000
    if mode == "near_budget":
        budget += max(1, cost//4000)
    assert 1 <= budget <= 10**15 and cost <= budget

    stage_width = max(5, n//10)
    stage = inverse//stage_width
    left, right = np.zeros(n, dtype=int), np.full(n,n-1,dtype=int)
    edges = set()
    window_spread = {
        "narrow_dense": max(2, min(9, n//25)),
        "staged": max(3, stage_width//3),
        "near_budget": max(3, n//4),
        "gain_risk_conflict": max(3, n//3),
    }
    if mode != "contested_hubs":
        z = window_spread[mode]
        left = np.maximum(0, inverse-rng.integers(0,z+1,size=n))
        right = np.minimum(n-1,inverse+rng.integers(0,z+1,size=n))
    if mode == "staged":
        left = np.maximum(0, np.maximum(left, stage*stage_width-stage_width//4))
        right = np.minimum(n-1,np.minimum(right, (stage+1)*stage_width-1+stage_width//4))
        for chain in range(max(2, min(20, n//8))):
            nodes = witness[chain::max(2, min(20,n//8))]
            edges.update(zip(nodes,nodes[1:]))
    density = {
        "narrow_dense": 8, "staged": 4, "near_budget": 2,
        "contested_hubs": 0, "gain_risk_conflict": 1,
    }[mode]
    target = min(5000, density*n, n*(n-1)//2)
    # Sample forward pairs without replacement when the target is dense.
    if target:
        a,b = np.triu_indices(n,1)
        for idx in rng.permutation(len(a)):
            if len(edges) >= target:
                break
            edges.add((witness[a[idx]], witness[b[idx]]))

    gain = rng.random((n,n))
    risk = rng.random((n,n))
    if mode == "narrow_dense":
        reachable_shape = np.abs(inverse[:,None]-inverse[None,:]) <= 12
        gain = 0.65*gain + 0.35*reachable_shape*rng.random((n,n))
    elif mode == "staged":
        successor_stage = (stage[None,:] == stage[:,None]+1)
        gain = 0.52*gain + 0.47*successor_stage
    elif mode == "near_budget":
        risk = 0.7*risk + 0.25*(1-gain)
    elif mode == "contested_hubs":
        hubs = rng.choice(n, size=max(2, n//20),replace=False)
        hub_mask = np.zeros(n)
        hub_mask[hubs] = 1
        gain = 0.45*gain + 0.53*hub_mask[None,:]
    elif mode == "gain_risk_conflict":
        risk = 0.12*risk + 0.86*gain

    gain = np.rint(gain*100000).astype(np.int64)
    risk = np.rint(risk*1000).astype(np.int64)
    np.fill_diagonal(gain,0)
    np.fill_diagonal(risk,0)
    assert 0 <= gain.min() <= gain.max() <= 100000
    assert 0 <= risk.min() <= risk.max() <= 1000
    with path.open("x",encoding="ascii",newline="\n") as f:
        print(n,initial,budget,file=f)
        for value,t,pr,out in zip(q,length,p_in,p_out):
            print(f"{value//1000}.{value%1000:03d}",t,pr,out,file=f)
        for matrix in (gain,risk):
            np.savetxt(f,matrix*0.001,fmt="%.3f")
        print(len(edges),file=f)
        for a,b in sorted(edges):
            print(a+1,b+1,file=f)
        for a,b in zip(left,right):
            print(a+1,b+1,file=f)
    witness_path = path.with_suffix(".witness")
    try:
        with witness_path.open("x",encoding="ascii") as f:
            print(*(witness+1),file=f)
        checked = subprocess.check_output(["./local_scorer",path,witness_path],text=True)
        assert "valid: yes\n" in checked and f"cost: {cost} / {budget}\n" in checked, checked
    finally:
        witness_path.unlink(missing_ok=True)
    return len(edges), float(np.mean(right-left+1)), cost, budget

def main():
    profiles = list(csv.DictReader(Path("profiles.csv").open()))
    ranked = sorted(profiles,key=lambda r:(int(r["n"]),int(r["point"])))
    modes = {int(r["point"]): MODES[i%len(MODES)] for i,r in enumerate(ranked)}
    folder = Path(sys.argv[1])
    folder.mkdir()
    with (folder/"metadata.csv").open("x",newline="") as f:
        wr = csv.writer(f)
        wr.writerow(("point","n","mode","edges","mean_window","witness_cost","budget"))
        for r in profiles:
            point,n = int(r["point"]),int(r["n"])
            mode = modes[point]
            wr.writerow((point,n,mode,*build(point,n,mode,folder/f"{point:02}.in")))
if __name__ == "__main__":
    main()
