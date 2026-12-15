"""配对检验七组模拟的预测误差。回传记录只在本机读取。"""
from pathlib import Path
import sys
from response import parse
from calibrated.compare import load, describe, pair


def report(filename, left, right):
    names = [left, right]
    if any(Path(tag).name != tag or not tag for tag in names) or left == right:
        raise ValueError('请指定两个不同版本的名字')
    observations = [list(map(float, vector)) for vector in parse(filename, names)]
    target = pair(*observations)
    count = sum(x != 0 for x in target)
    print('回传总分差', f'{sum(target):+.5f}')
    root = Path(__file__).resolve().parent
    for name in ('personal', 'calibrated', 'contrast', 'dependence', 'blocks', 'compatible', 'feedback'):
        files = [root / name / (tag + '.csv') for tag in names]
        if not all(f.is_file() for f in files):
            print(name, '缺少本地对照结果，已跳过')
            continue
        local = [load(f) for f in files]
        print(name)
        for tag, pred, actual in zip(names, local, observations):
            describe(tag, pred, actual)
        prediction = pair(*local)
        describe('版本分差', prediction, target)
        diff = sum(prediction)
        hits = sum(x*y > 0 for x, y in zip(prediction, target))
        print('模拟总分差', f'{diff:+.5f}', '总分差误差', f'{diff-sum(target):+.5f}',
              '非平分点上方向相同', hits, '/', count)


if __name__ == '__main__':
    if len(sys.argv) != 4:
        raise SystemExit('用法 python3 model_check.py 回传.csv 基准版本 对照版本')
    report(*sys.argv[1:])
