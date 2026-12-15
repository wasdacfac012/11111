"""用本地评测截图或转录的 CSV 重新估计参数。不会覆盖固定输入或发布截图。"""
import argparse
import csv
from decimal import Decimal
import hashlib
import math
import multiprocessing as mp
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from generate import build

PROXY_SHA = '34394ec151d97f1aa96098ddc7f5f95b37d48ac76e055dd59598ec8036e69802'
FAMILIES = (
    'open flat chains band scarce chains flat open band flat open scarce chains '
    'open flat band chains scarce flat band open scarce chains open band'
).split()


def observations(source):
    if source.suffix.lower() == '.csv':
        with source.open(encoding='utf-8-sig') as f:
            data = list(csv.DictReader(f))
    else:
        text = subprocess.check_output(
            ['tesseract', str(source), 'stdout', '-l', 'eng', '--psm', '6'], text=True)
        pattern = (r'#(\d+): OK \[(\d+)ms, (\d+)MB\]: points ([\d.]+) '
                   r'score ([\d.]+)')
        data = []
        for i, ms, mb, a, b in re.findall(pattern, text):
            if Decimal(a) != Decimal(b):
                raise ValueError(f'第 {i} 行的两列分数不一致')
            data.append(dict(point=i, milliseconds=ms, megabytes=mb, score=a))
        total = re.search(r'Partial result: ([\d.]+) points', text)
        rounded = sum(Decimal(r['score']).quantize(Decimal('0.001')) for r in data)
        if total and rounded != Decimal(total[1]):
            raise ValueError('逐点分数的三位小数之和与截图标题不符，请检查转录')
    if [int(r['point']) for r in data] != list(range(1,26)):
        raise ValueError('需要 1 到 25 号点，每点一行')
    return data


def size_estimate(t, m):
    # 规模档位为本次建模假设，不能从峰值内存直接反演。
    if t <= 30:
        return 13
    if m <= 8:
        return 100
    if m <= 18:
        return max(100, 200 + 25 * (m - 16))
    if m <= 24:
        return 320 + 30 * (m - 22)
    if m >= 35:
        return 500
    return max(210, 410 + 35 * (m - 33))


def fit(row):
    i = int(row['point'])
    y = float(row['score'])
    if not 0 < y < 79:
        raise ValueError('本模型只适用于该批次的正常得分范围')
    n = size_estimate(int(row['milliseconds']), int(row['megabytes']))
    family = FAMILIES[i-1]
    tight = family == 'scarce'
    initial = 1.002 if tight else max(1.01, 1 / math.log(79 / y))
    spec = dict(point=i, n=n, family=family, slack=initial, strength=.94)
    path = Path(f'{i:02}.in')
    out = path.with_suffix('.out')
    for step in range(4):
        price, q = build(spec, 405001, path)
        with path.open('rb') as src, out.open('wb') as dst:
            env = dict(os.environ, SOLVER_SECONDS='1.45', SOLVER_SEED='20261208')
            subprocess.run(['./proxy'], env=env, stdin=src, stdout=dst, check=True, timeout=7)
        result = subprocess.check_output(['./local_scorer', path, out], text=True)
        cost, budget, gain, _, pts = map(float, re.findall(r'[0-9.]+', result))
        if step == 3 or abs(pts - y) < .045:
            break
        # 暂时固定路径，用费用指数项反求预算。紧预算类仅调收益倍率。
        need = cost / budget + math.log(pts / y)
        slack = 1.002 if tight else min(3, max(1.002, cost / (price * max(.05, need))))
        factor = y / pts * math.exp(cost / (price * slack) - cost / budget)
        strength = spec['strength'] * ((q + gain) * factor - q) / gain
        spec.update(slack=round(slack, 9), strength=round(max(.2, min(1, strength)), 7))
    return spec


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('record', type=Path)
    p.add_argument('proxy_source', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    src = args.proxy_source.resolve()
    dest = args.output.resolve()
    if dest.exists():
        raise FileExistsError(dest)
    if hashlib.sha256(src.read_bytes()).hexdigest() != PROXY_SHA:
        raise ValueError('代理程序与交接包版本不同')
    data = observations(args.record)
    home = Path(__file__).resolve().parent
    here = Path.cwd()
    with TemporaryDirectory() as work:
        try:
            os.chdir(work)
            subprocess.run(['g++','-O3','-std=gnu++23',src,'-o','proxy'], check=True)
            subprocess.run(['g++','-O3','-std=c++17',home/'local_scorer.cpp','-o','local_scorer'], check=True)
            with mp.Pool(4) as pool:
                rows = pool.map(fit, data, chunksize=1)
        finally:
            os.chdir(here)
    with dest.open('x', newline='') as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
