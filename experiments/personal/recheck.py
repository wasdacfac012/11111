"""从输入压缩包和存档排列复算三种子总分。仅依赖 Python 标准库与 g++。"""
import csv
import json
import subprocess
import sys
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory

from zipfile import ZipFile
import hashlib
import os

SCORER = "b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e"
SEEDS = (20261208, 4018813, 7388503)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(ok, item):
    if not ok:
        raise ValueError(f'校验失败，文件或记录为 {item}')


def inputs(directory):
    cases = {}
    with ZipFile('inputs.zip') as archive:
        for line in Path('fixed.sha256').read_text().splitlines():
            digest, filename = line.split()
            stem = Path(filename).stem
            require(stem not in cases and filename == f'validation/{stem}.in', filename)
            path = directory / (stem + '.in')
            path.write_bytes(archive.read(filename))
            require(sha(path) == digest, filename)
            cases[stem] = path
    require(set(cases) == {f'{i:02}' for i in range(1, 26)}, 'fixed.sha256')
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
    os.chdir(Path(__file__).resolve().parent)
    require(sha('local_scorer.cpp') == SCORER, 'local_scorer.cpp')
    with TemporaryDirectory() as folder:
        cases = inputs(Path(folder))
        binary = 'local_scorer.exe' if os.name == 'nt' else 'local_scorer'
        scorer = Path(folder) / binary
        subprocess.run(['g++', '-O3', '-std=c++17', 'local_scorer.cpp', '-o', scorer], check=True)
        baseline = None
        default = ['N87', '20', 'Proxy'] + sorted(p.stem for p in Path('archive').glob('N*.cpp'))
        for tag in sys.argv[1:] or default:
            mean = replay(tag, cases, scorer, Path(folder) / 'order.out')
            if baseline is None:
                baseline = mean
            else:
                print('相对首个版本的均值差', f'{mean - baseline:+.10f}')
