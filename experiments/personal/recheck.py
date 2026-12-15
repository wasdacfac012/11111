"""复核已存档的输出。固定用例由同目录下的 generate.py 恢复。"""
import csv
import json
import subprocess
import sys
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

from bench import SCORER, SEEDS, sha


def require(ok, item):
    if not ok:
        raise ValueError(f'校验失败，文件或记录为 {item}')


def inputs():
    cases = {}
    for line in Path('fixed.sha256').read_text().splitlines():
        digest, filename = line.split()
        path = Path(filename)
        require(sha(path) == digest, filename)
        cases[path.stem] = path
    require(len(cases) == 25, 'fixed.sha256')
    return cases


def replay(name, cases, scorer, path):
    data = json.loads(Path(f'{name}.orders.json').read_bytes())
    with Path(f'{name}.csv').open(newline='') as csv_file:
        rows = list(csv.DictReader(csv_file))
    expected = {(case, str(seed)) for case in cases for seed in SEEDS}
    require(len(rows) == len(data) == len(expected) == 75, name)
    totals = dict.fromkeys(SEEDS, Decimal(0))
    for row in rows:
        case, seed = row['case'], row['seed']
        expected.remove((case, seed))
        key = case + '_' + seed
        path.write_bytes(data[key].encode('ascii'))
        require(sha(path) == row['sha256'], key)
        result = subprocess.run([scorer, cases[case], path], check=True,
                                capture_output=True, text=True)
        fields = dict(line.split(': ', 1) for line in result.stdout.splitlines())
        require(fields['valid'] == 'yes' and row['valid'] == '1', key)
        require(fields['points'] == row['points'], key)
        totals[int(seed)] += Decimal(fields['points'])
    require(not expected, name)
    mean = sum(totals.values()) / len(SEEDS)
    print(name, *totals.values(), '均值', f'{mean:.10f}')
    return mean


if __name__ == '__main__':
    require(sha('local_scorer.cpp') == SCORER, 'local_scorer.cpp')
    cases = inputs()
    with TemporaryDirectory() as folder:
        scorer = Path(folder) / 'local_scorer'
        subprocess.run(['g++', '-O3', '-std=c++17', 'local_scorer.cpp', '-o', scorer], check=True)
        baseline = None
        for tag in sys.argv[1:] or ['20', 'N87']:
            mean = replay(tag, cases, scorer, Path(folder) / 'order.out')
            if baseline is None:
                baseline = mean
            else:
                print('相对首个版本的均值差', f'{mean - baseline:+.10f}')
