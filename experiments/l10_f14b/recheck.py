"""用归档输入和未修改的评分器复判一版或多版的 150 个排列。"""
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
import zipfile
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ZIP = HERE.parents[1] / 'handoff/Astra_L10Fast_full.zip'
SEEDS = (20261208, 4018813, 7388503)


def check(data, digest):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f'校验失败，期望 {digest}')
    return data


def load(work):
    with zipfile.ZipFile(ZIP) as archive:
        src = check(archive.read('local_scorer.cpp'),
                    'b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e')
        manifest = check(archive.read('inputs.sha256'),
                         'a34b7e1a9e3cc7e9a5ce8374dc0c36debc728be3328d4ab56fbc90093f747599')
        for line in manifest.decode().splitlines():
            digest, name = line.split()
            (work / name).write_bytes(check(archive.read('inputs/' + name), digest))
    (work / 'scorer.cpp').write_bytes(src)
    subprocess.run(['g++', '-O2', '-std=c++23', 'scorer.cpp', '-o', 'scorer'], cwd=work, check=True)


def score(work, version):
    orders = json.loads((HERE / f'{version}.orders.json').read_text())
    with (HERE / f'{version}.csv').open() as f:
        rows = list(csv.DictReader(f))
    expected = {r['case'] + '_' + r['seed']: r for r in rows}
    if len(rows) != 150 or len(expected) != 150 or expected.keys() != orders.keys():
        raise ValueError('数据缺失或重复')
    for group in ('S01', 'S02'):
        totals = []
        for seed in SEEDS:
            total = Decimal(0)
            for i in range(1, 26):
                case = f'{group}-{i:02d}'
                key = f'{case}_{seed}'
                row = expected[key]
                out = (' '.join(map(str, orders[key])) + '\n').encode()
                (work / 'out').write_bytes(check(out, row['output_sha256']))
                result = subprocess.check_output(
                    ['./scorer', case + '.in', 'out'], cwd=work, text=True)
                fields = dict(line.split(': ', 1) for line in result.splitlines() if ': ' in line)
                if (fields.get('valid') != 'yes' or row['valid'] != '1' or
                        any(Decimal(fields[k].split()[0]) != Decimal(row[k])
                            for k in ('points', 'cost', 'gain', 'risk'))):
                    raise ValueError(f'{version} {key} 复判不符')
                total += Decimal(fields['points'])
            totals.append(total)
        print(version, group, '75/75', *(f'{t:.6f}' for t in totals),
              f'均值 {sum(totals) / len(totals):.6f}')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        load(Path(tmp))
        for version in sys.argv[1:] or ['f13','f14b']:
            score(Path(tmp), version)
