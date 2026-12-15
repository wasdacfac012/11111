"""按完整 25 例比较所有种子组合，只诊断模拟模型，不用于晋级。"""
import csv
from decimal import Decimal
from pathlib import Path
import sys

SEEDS = (20261208, 4018813, 7388503)


def totals(file):
    with file.open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    results = dict.fromkeys(SEEDS, Decimal(0))
    expected = {(seed, i) for seed in SEEDS for i in range(1, 26)}
    for row in rows:
        key = int(row['seed']), int(row['case'])
        if key not in expected or row['valid'] != '1':
            raise ValueError(f'{file} 中存在错误或重复的记录')
        expected.remove(key)
        score = Decimal(row['points'])
        if not score.is_finite() or not 0 <= score <= 100:
            raise ValueError(f'{file} 分数错误')
        results[key[0]] += score
    if expected:
        raise ValueError(f'{file} 缺少记录')
    return list(results.values())


def audit(root, a, b):
    x, y = (totals(root / (tag + '.csv')) for tag in (a, b))
    paired = [v - u for u, v in zip(x, y)]
    spread = [v - u for u in x for v in y]
    print(root.name, '配对分差', *(f'{s:+.3f}' for s in paired),
          '均值', f'{sum(paired)/3:+.3f}',
          '交叉范围', f'{min(spread):+.3f}', '至', f'{max(spread):+.3f}')


if __name__ == '__main__':
    base = Path(__file__).resolve().parent
    a, b = sys.argv[1:] or ('N87', 'N229')
    for case_group in ('personal', 'calibrated', 'contrast', 'dependence', 'blocks', 'compatible', 'feedback'):
        audit(base / case_group, a, b)
