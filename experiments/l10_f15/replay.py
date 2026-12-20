"""在独立目录核对原始数据、所有输出和统计值。加 --run 重跑四组（每组各三个种子）。"""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import argparse
import csv
import io
import os
import subprocess
import time

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
ATLAS = REPO / "experiments/atlas"
ARCHIVE_SHA = "53c98709d4b56648688453833afe5650d1c2e6bc4bb2fc1ea5e4abe6703c7c4f"
SCORER_SHA = "b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e"
SEEDS = [20261208, 4018813, 7388503]
SETS = {g: [f"{g}-{i:02d}" for i in range(1, 26)] for g in ("S02","S01","T08")}
SETS["X25"] = (HERE / "extra25.txt").read_text().splitlines()
SOURCES = {"F14": REPO / "AstraL10F14.cpp", "F15": HERE / "AstraL10F15.cpp"}

def digest(data):
    return sha256(data).hexdigest()

def archive():
    path = ATLAS / "Astra626_All.zip"
    if path.stat().st_size < 1024:
        common = subprocess.check_output(["git","rev-parse","--git-common-dir"],cwd=REPO,text=True).strip()
        path = REPO / common / "lfs/objects/53/c9" / ARCHIVE_SHA
    if not path.is_file():
        raise SystemExit("需要 Git LFS 的 Astra626_All.zip，获取方式见 README.md")
    with path.open("rb") as f:
        h = sha256()
        for data in iter(lambda: f.read(1024*1024), b""):
            h.update(data)
        assert h.hexdigest() == ARCHIVE_SHA
    return path

def prepare(work):
    with (ATLAS / "inputs.csv").open(encoding="utf-8-sig") as f:
        data = {r["输入ID"]:r for r in csv.DictReader(f)}
    assert len(data) == 350
    chosen = sum(SETS.values(), [])
    assert len(chosen) == len({data[c]["输入SHA256"] for c in chosen}) == 100
    with ZipFile(archive()) as outer:
        with ZipFile(io.BytesIO(outer.read("Astra_inputs_350.zip"))) as source:
            scorer = source.read("local_scorer.cpp")
            assert digest(scorer) == SCORER_SHA
            (work/"local_scorer.cpp").write_bytes(scorer)
            for c in chosen:
                raw = source.read(data[c]["输入文件"])
                assert digest(raw) == data[c]["输入SHA256"], c
                (work / (c+".in")).write_bytes(raw)
    subprocess.run(["g++","-std=c++23","-O2","local_scorer.cpp","-o","scorer"],cwd=work,check=True)

def score(work, c, path):
    output = subprocess.check_output([work/"scorer", work/(c+".in"), path],text=True)
    d = dict(line.split(": ",1) for line in output.strip().splitlines())
    assert d["valid"] == "yes"
    return d

def verify(work):
    for version, path in SOURCES.items():
        assert digest(path.read_bytes()) == dict(line.split() for line in (HERE/"sources.txt").read_text().splitlines())[version]
    batches = dict(SETS, **{"S02-R": SETS["S02"]})
    expected = {(v,g,s,c) for v in SOURCES for g in batches for s in SEEDS for c in batches[g]}
    totals = defaultdict(Decimal)
    cells = {}
    with ZipFile(HERE/"outputs.zip") as outputs, (HERE/"runs.csv").open() as log:
        for r in csv.DictReader(log):
            v,g,s,c = r["version"],r["group"],int(r["seed"]),r["case"]
            expected.remove((v,g,s,c))
            assert r["valid"] == "1" and r["code"] == "0" and float(r["seconds"]) < 5
            out = work/"verify.out"
            out.write_bytes(outputs.read(f"{v}/{g}/{c}_{s}.out"))
            d = score(work,c,out)
            for k in ("points","gain","risk"):
                assert Decimal(d[k]) == Decimal(r[k]), (v,g,s,c,k)
            assert d["cost"].split()[0] == r["cost"]
            cells[v,g,s,c] = Decimal(d["points"])
            totals[v,g,s] += cells[v,g,s,c]
    assert not expected
    groups = {(v,g) for v in SOURCES for g in batches}
    with (HERE/"scores.csv").open() as f:
        for r in csv.DictReader(f):
            v,g = r["version"],r["group"]
            groups.remove((v,g))
            a = [totals[v,g,s] for s in SEEDS]
            assert a == [Decimal(r[str(s)]) for s in SEEDS]
            assert r["mean"] == f"{sum(a)/3:.10f}"
            baseline = sum(totals["F14",g,s] for s in SEEDS)/3
            assert r["vs_F14"] == f"{sum(a)/3-baseline:+.10f}"
            print(v,g,*a,r["mean"],flush=True)

    assert not groups
    remaining = {(g,c) for g in batches for c in batches[g]}
    with (HERE/"comparison.csv").open() as f:
        for r in csv.DictReader(f):
            g,c = r["group"],r["case"]
            remaining.remove((g,c))
            a,b = [sum(cells[v,g,s,c] for s in SEEDS)/3 for v in SOURCES]
            assert [r["F14"],r["F15"],r["delta"]] == [f"{a:.10f}",f"{b:.10f}",f"{b-a:+.10f}"]
    assert not remaining
    print("已核验",len(cells),"份结果")

def run(work, save):
    cpus = sorted(os.sched_getaffinity(0))[:4]
    for v,src in SOURCES.items():
        s = src.read_text()
        start = "int main(){using namespace routing;"
        assert s.count(start) == 1
        s = s.replace(start,"int main(int argc,char**argv){using namespace routing;if(argc>1)cM=atoll(argv[1]);")
        (work/(v+".cpp")).write_text(s)
        subprocess.run(["g++","-std=c++23","-O2",v+".cpp","-o",v],cwd=work,check=True)
    def solve(v,c,s,cpu):
        path = save / f"{v}_{c}_{s}.out"
        with (work/(c+".in")).open("rb") as f, path.open("wb") as out:
            t = time.monotonic()
            subprocess.run(["taskset","-c",str(cpu),work/v,str(s)],stdin=f,stdout=out,check=True,timeout=15)
            wall = time.monotonic()-t
        return Decimal(score(work,c,path)["points"]),wall
    for i,(g,cases) in enumerate(SETS.items()):
        for j,s in enumerate(SEEDS):
            for v in (["F14","F15"] if (i+j)%2 else ["F15","F14"]):
                def batch(index):
                    return [solve(v,c,s,cpus[index]) for c in cases[index::len(cpus)]]
                with ThreadPoolExecutor(len(cpus)) as pool:
                    results = sum(pool.map(batch,range(len(cpus))),[])
                print(v,g,s,sum(p for p,_ in results),max(t for _,t in results),flush=True)

if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",type=Path,help="重跑时指定新的输出目录")
    args = parser.parse_args()
    with TemporaryDirectory(dir=Path.cwd()) as tmp:
        work = Path(tmp)
        prepare(work)
        if args.run:
            args.run.mkdir(parents=True,exist_ok=False)
            run(work,args.run.resolve())
        else:
            verify(work)
