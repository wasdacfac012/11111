"""复核上传的 F13 与保留版 F15 在 T08、X25、S03 上的配对成绩。"""
import csv
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from zipfile import ZipFile
from replay import HERE, REPO, SEEDS, SETS, prepare, score, digest

def verify(work):
    prepare(work)
    source = REPO/"experiments/l10_f14/AstraL10F13.cpp"
    assert digest(source.read_bytes())=="d98bb6770d1b78660aafc9927f53a071860fd7828b1d5818fa5af560b8224c34"
    assert digest((HERE/"AstraL10F15.cpp").read_bytes())==dict(line.split() for line in (HERE/"sources.txt").read_text().splitlines())["F15"]
    subprocess.run(["python3", REPO/"experiments/jizhun_s03/rebuild.py"],cwd=work,check=True)
    (work/"inputs/scorer").symlink_to(work/"scorer")
    groups = {"T08":SETS["T08"], "X25":SETS["X25"], "S03":[f"S03-{i:02d}" for i in range(1,26)]}
    all_rows = {}
    with ZipFile(HERE/"extra_outputs.zip") as extra, ZipFile(HERE/"outputs.zip") as prior, (HERE/"extra_runs.csv").open() as log:
        for r in csv.DictReader(log):
            v,g,s,c = r["version"],r["group"],int(r["seed"]),r["case"]
            out = work/"item.out"
            name = f"{v}/{g}/{c}_{s}.out"
            out.write_bytes((prior if v=="F15" and g!="S03" else extra).read(name))
            report = score(work/"inputs" if g=="S03" else work,c,out)
            assert (v,g,s,c) not in all_rows
            assert r["code"]=="0" and r["valid"]=="1" and float(r["seconds"])<5
            assert report["cost"].split()[0]==r["cost"]
            for k in ("risk","gain","points"):
                assert Decimal(report[k])==Decimal(r[k])
            all_rows[v,g,s,c] = Decimal(report["points"])
    for g,cs in groups.items():
        results = []
        for v in ("F13","F15"):
            totals = [sum(all_rows.pop((v,g,s,c)) for c in cs) for s in SEEDS]
            print(g,v,*totals,f"{sum(totals)/3:.10f}")
            results.append(totals)
        delta = [b-a for a,b in zip(*results)]
        print(g,"F15-F13",*delta,f"{sum(delta)/3:+.10f}")
    assert not all_rows

if __name__=="__main__":
    with TemporaryDirectory(dir=Path.cwd()) as tmp:
        verify(Path(tmp))
