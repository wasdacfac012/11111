"""从 personal 的冻结清单再生独立组并复判归档。"""
import csv
import json
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path

from recheck import HERE, SEEDS, check

PERSONAL = HERE.parent / 'personal'


def prepare(work):
    for name in ['profiles.csv', 'generate.py', 'sibling1.sha256']:
        shutil.copyfile(PERSONAL / name, work / name)
    src = check((PERSONAL / 'local_scorer.cpp').read_bytes(),
                'b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e')
    (work / 'scorer.cpp').write_bytes(src)
    subprocess.run(['g++', '-std=c++23', '-O2', 'scorer.cpp', '-o', 'local_scorer'],
                   cwd=work, check=True)
    subprocess.run([sys.executable, 'generate.py', 'sibling1', '810019'], cwd=work, check=True)
    subprocess.run(['sha256sum', '-c', '--quiet', 'sibling1.sha256'], cwd=work, check=True)


def verify(work, version):
    orders = json.loads((HERE / f'{version}.sibling1.orders.json').read_text())
    with (HERE / f'{version}.sibling1.csv').open() as f:
        rows = list(csv.DictReader(f))
    expected = {f"{int(r['case']):02}_{r['seed']}": r for r in rows}
    if len(rows) != 75 or len(expected) != 75 or expected.keys() != orders.keys():
        raise ValueError('独立组记录不完整')
    totals = []
    for seed in SEEDS:
        total = Decimal(0)
        for i in range(1, 26):
            key = f'{i:02}_{seed}'
            (work / 'out').write_text(' '.join(map(str, orders[key])) + '\n')
            result = subprocess.check_output(
                ['./local_scorer', f'sibling1/{i:02}.in', 'out'], cwd=work, text=True)
            fields = dict(line.split(': ', 1) for line in result.splitlines() if ': ' in line)
            if fields.get('valid') != 'yes' or any(
                    Decimal(fields[k].split()[0]) != Decimal(expected[key][k])
                    for k in ('points', 'cost', 'gain', 'risk')):
                raise ValueError(f'{version} {key} 独立复判失败')
            total += Decimal(fields['points'])
        totals.append(total)
    print(version, 'sibling1 75/75', *(f'{t:.6f}' for t in totals),
          f'均值 {sum(totals)/len(totals):.6f}')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        prepare(Path(tmp))
        for version in sys.argv[1:] or ['f13','f14b']:
            verify(Path(tmp), version)
