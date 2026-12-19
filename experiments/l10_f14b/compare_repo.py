"""在同一套 S02 输入上复判四版归档，或在临时目录里重新计时。"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from decimal import Decimal
from hashlib import sha256
import json
import os
from pathlib import Path
import random
import subprocess
import tempfile
import time

from recheck import HERE, SEEDS, load

ROOT = HERE.parents[1]
SOURCES = {
    'F13': HERE.parent / 'l10_f14/AstraL10F13.cpp',
    'F14B': ROOT / 'AstraL10F14B.cpp',
    'F14': ROOT / 'AstraL10F14.cpp',
    'M04': HERE.parent / 'jizhun_s03/m04.cpp',
}


def jobs():
    rng = random.Random(22353)
    for t in range(3):
        batch = [(f'S02-{i:02d}', SEEDS[(i+t) % 3]) for i in range(1, 26)]
        rng.shuffle(batch)
        yield from batch


def build(work):
    for version, path in SOURCES.items():
        code = path.read_text()
        head = 'int main(){using namespace routing;'
        if code.count(head) != 1:
            raise ValueError(path)
        (work / 'bench.cpp').write_text(code.replace(head,
            'int main(int argc,char** argv){using namespace routing;if(argc>1)cM=strtoull(argv[1],nullptr,10);'))
        subprocess.run(['g++', '-std=c++23', '-O2', 'bench.cpp', '-o', version],
                       cwd=work, check=True)


def compare(work, rerun):
    names = list(SOURCES)
    tasks = list(jobs())
    cpus = sorted(os.sched_getaffinity(0))[:4]
    if not rerun:
        cpus = [0]
        orders = json.loads((HERE / 'comparison.orders.json').read_text())
        with (HERE / 'comparison.csv').open() as f:
            rows = list(csv.DictReader(f))
        archive = {(r['version'], r['case'], int(r['seed'])): r for r in rows}
        if len(orders) != 300 or len(rows) != 300 or len(archive) != 300:
            raise ValueError('记录不完整')
    hashes = {v: sha256(src.read_bytes()).hexdigest() for v, src in SOURCES.items()}

    def worker(i):
        out = work / f'{i}.out'
        results = []
        for k, (case, seed) in enumerate(tasks[i::len(cpus)]):
            for t in range(len(names)):
                version = names[(i+k+t) % len(names)]
                key = f'{version}_{case}_{seed}'
                if rerun:
                    with (work / f'{case}.in').open('rb') as f:
                        start = time.monotonic()
                        data = subprocess.check_output(
                            ['taskset', '-c', str(cpus[i]), './'+version, str(seed)],
                            cwd=work, stdin=f, timeout=15)
                        elapsed = time.monotonic() - start
                else:
                    row = archive[version, case, seed]
                    data = (' '.join(map(str, orders[key]))+'\n').encode()
                    elapsed = float(row['seconds'])
                    if hashes[version] != row['source_sha256'] or sha256(data).hexdigest() != row['output_sha256']:
                        raise ValueError(key)
                out.write_bytes(data)
                text = subprocess.check_output(
                    ['./scorer', case+'.in', out], cwd=work, text=True)
                fields = dict(line.split(': ', 1) for line in text.splitlines() if ': ' in line)
                value = Decimal(fields['points'])
                if fields['valid'] != 'yes' or not 0 < elapsed <= 5:
                    raise ValueError(key)
                if not rerun and value != Decimal(row['points']):
                    raise ValueError(key)
                results.append((version, seed, value))
        return results

    with ThreadPoolExecutor(len(cpus)) as pool:
        results = [x for batch in pool.map(worker, range(len(cpus))) for x in batch]
    for version in names:
        totals = []
        for seed in SEEDS:
            scores = [x for v, s, x in results if (v, s) == (version, seed)]
            if len(scores) != 25:
                raise ValueError((version, seed))
            totals.append(sum(scores))
        print(version, '75/75', *(f'{x:.6f}' for x in totals), f'均值 {sum(totals)/3:.6f}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rerun', action='store_true', help='重新编译并限时求解')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        load(work)
        if args.rerun:
            build(work)
        compare(work, args.rerun)
