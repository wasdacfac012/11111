"""Generate local instances and benchmark two single-file solvers without a judge.
Run with Python 3.10+ and g++ on PATH. Each run uses a new output directory.
"""
import argparse
import csv
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path
import random
import subprocess
import time


@dataclass
class Instance:
    initial: int
    budget: int
    jobs: list
    arcs: set
    windows: list
    gain: list
    risk: list

    def write(self, path):
        with path.open("w", encoding="ascii") as out:
            print(len(self.jobs), self.initial, self.budget, file=out)
            for job in self.jobs:
                print(*job, file=out)
            for matrix in (self.gain, self.risk):
                for row in matrix:
                    print(*(f"{a/1000:.3f}" if a else 0 for a in row), file=out)
            print(len(self.arcs), file=out)
            for i, j in sorted(self.arcs):
                print(i+1, j+1, file=out)
            for window in self.windows:
                print(*window, file=out)

    def score(self, answer):
        n = len(self.jobs)
        path = [int(v)-1 for v in answer.split()]
        if sorted(path) != list(range(n)):
            raise ValueError("Not a permutation")
        pos = {u: k for k, u in enumerate(path, 1)}
        if any(pos[a] >= pos[b] for a, b in self.arcs):
            raise ValueError("Precedence violation")
        ctx, cost, quality, gain, risk = self.initial, 0, 0, 0, 0
        for i in path:
            lo, hi = self.windows[i]
            if not lo <= pos[i] <= hi:
                raise ValueError("Position violation")
            q, size, price_in, price_out = self.jobs[i]
            cost += ctx*price_in + size*price_out
            ctx += size
            quality += q*1000
        if cost > self.budget:
            raise ValueError("Over budget")
        for a, b in zip(path, path[1:]):
            gain += self.gain[a][b]
            risk += self.risk[a][b]
        denom = quality + 100000*(n-1)
        ratio = (quality+gain)/denom if denom else 1
        return 100*ratio*math.exp(-cost/self.budget - .000002*risk)


def make(seed, n, width, kind):
    r = random.Random(seed)
    initial = r.randint(1, 200000)
    jobs = [(r.randint(0, 100), r.randint(0, 50000),
             r.randint(1, 10000), r.randint(1, 10000)) for _ in range(n)]
    route = list(range(n))
    r.shuffle(route)
    chains = [[] for _ in range(width)]
    for k, u in enumerate(route):
        chains[r.randrange(width) if k >= width else k].append(u)
    edges = {edge for row in chains for edge in zip(row, row[1:])}
    if kind in ("cross", "mixed"):
        for _ in range(n if kind == "cross" else n//4):
            a, b = sorted(r.sample(range(n), 2))
            edges.add((route[a], route[b]))
    ctx, cost = initial, 0
    for x in route:
        _, size, pin, pout = jobs[x]
        cost += ctx*pin + size*pout
        ctx += size
    slack = dict(tight=1, loose=50, cross=1.4, mixed=1.05, normal=2, sparse=1.5)
    budget = min(10**15, int(cost*slack[kind]))

    def value(a, b, risk):
        if a == b:
            return 0
        z = r.random()
        if kind == "sparse" and not risk:
            z = z**5
        return int(f"{z*(1 if risk else 100):.3f}".replace(".", ""))

    gain, risk = [
        [[value(i, j, flag) for j in range(n)] for i in range(n)]
        for flag in (False, True)
    ]
    windows = [(1, n)] * n
    if kind == "mixed":
        pos = {x: i for i, x in enumerate(route, 1)}
        for i in range(n):
            h = pos[i]
            windows[i] = max(1, h-r.randint(0, n//4)), min(n, h+r.randint(0, n//4))
    return Instance(initial, budget, jobs, edges, windows, gain, risk)


def schedule(group, seed):
    r = random.Random(seed)
    if group == "sparse":
        for i in range(24):
            w = [4, 5, 6, 8, 10, 12, 15, 20][i % 8]
            yield "sparse", w, r.randint(360, 500), r.getrandbits(55)
    elif group == "wide":
        for kind in ["normal", "loose", "tight", "cross"]:
            for i in range(12):
                w = [4, 5, 6, 8, 10, 12][i % 6]
                yield kind, w, r.randint(350, 500), r.getrandbits(51)
    else:
        for kind in ["loose", "normal", "sparse", "tight", "cross", "mixed"]:
            for w in [4, 5, 8, 12, 20]:
                yield kind, w, r.randint(360, 500), r.getrandbits(50)


def main():
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--base", type=Path, default=repo/"Astra12.cpp")
    parser.add_argument("--candidate", type=Path, default=repo/"Astra20.cpp")
    seeds = {"sparse": 307108397, "wide": 31073103, "mixed": 2307405}
    parser.add_argument("--group", choices=seeds, default="sparse")
    parser.add_argument("--seed", type=int)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--siblings", type=int, default=4)
    args = parser.parse_args()
    seed = args.seed if args.seed is not None else seeds[args.group]
    root = args.output.resolve()
    root.mkdir(parents=True)
    binaries = [root/"reference.exe", root/"candidate.exe"]
    for source, binary in zip((args.base, args.candidate), binaries):
        print(source, hashlib.sha256(source.read_bytes()).hexdigest())
        subprocess.run(["g++", "-O3", "-std=c++17", source, "-o", binary], check=True)

    rng = random.Random(seed+117)
    totals = {"primary": [0., 0.], "confirmation": [0., 0.]}
    with (root/"results.csv").open("x", newline="") as log:
        writer = csv.writer(log)
        writer.writerow("sample group kind width n seed base candidate delta_pct valid_base valid_candidate wall_base wall_candidate".split())

        def run(name, stage, kind, width, n, sample_seed):
            data = make(sample_seed, n, width, kind)
            case = root/(name+".in")
            data.write(case)
            scores, valid, wall = [0., 0.], [False, False], [0., 0.]
            for i in rng.sample([0, 1], 2):
                start = time.monotonic()
                with case.open("rb") as fi:
                    try:
                        proc = subprocess.run([binaries[i]], stdin=fi, capture_output=True, timeout=9, check=True)
                        wall[i] = time.monotonic()-start
                        (root/f"{name}.{i}.out").write_bytes(proc.stdout)
                        scores[i] = data.score(proc.stdout)
                        valid[i] = True
                    except (ValueError, subprocess.SubprocessError) as err:
                        wall[i] = time.monotonic()-start
                        print(name, i, err)
                totals[stage][i] += scores[i]
            pct = (scores[1]/scores[0]-1)*100 if scores[0] else None
            writer.writerow([name, stage, kind, width, n, sample_seed, *scores, pct, *valid, *wall])
            log.flush()
            print(name, kind, width, n, *scores, flush=True)
            return pct is not None and pct >= 10

        for i, spec in enumerate(schedule(args.group, seed)):
            if args.limit is not None and i >= args.limit:
                break
            if run(str(i), "primary", *spec):
                kind, width, n, _ = spec
                key = f"{kind}_{width:02}_{i:02}_{n}"
                siblings = random.Random("confirmation-20-"+key)
                for j in range(args.siblings):
                    run(f"{i}_{j}", "confirmation", *spec[:3], siblings.getrandbits(56))
    for stage, (x, y) in totals.items():
        if x:
            print(stage, x, y, f"{(y/x-1)*100:+.3f}%")


if __name__ == "__main__":
    main()
