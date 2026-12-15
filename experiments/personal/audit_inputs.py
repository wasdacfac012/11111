"""检查本批次生成的输入。可行性由生成阶段的原版评分器另行检验。"""
import csv
import hashlib
from pathlib import Path
import re
import sys
from zipfile import ZipFile

NUMBER = rb'(?:100\.000|[0-9]{1,2}\.[0-9]{3})'
RISK = rb'(?:1\.000|0\.[0-9]{3})'


def require(condition, message):
    if not condition:
        raise ValueError(message)


def integers(line, size):
    values = line.split()
    require(len(values) == size and all(x.isdigit() for x in values), line)
    return list(map(int, values))


def check(raw, expected_n):
    lines = iter(raw.splitlines())
    n, initial, budget = integers(next(lines), 3)
    require(1 <= n <= 500 and n == expected_n, '任务数')
    require(1 <= initial <= 200000 and 1 <= budget <= 10**15, '上下文或预算')
    for _ in range(n):
        q, other = next(lines).split(b' ', 1)
        require(re.fullmatch(NUMBER, q), '能力值')
        tokens, p, r = integers(other, 3)
        require(0 <= tokens <= 50000 and 1 <= p <= 10000 and 1 <= r <= 10000, '长度或单价')
    for item in (NUMBER, RISK):
        row = re.compile(item + (rb'(?: ' + item + rb'){%d}' % (n-1)))
        for i in range(n):
            line = next(lines)
            require(row.fullmatch(line) and line.split()[i] == b'0.000', '矩阵行或对角线')
    m, = integers(next(lines), 1)
    require(0 <= m <= 5000, '依赖数量')
    adj = [set() for _ in range(n+1)]
    degree = [0] * (n+1)
    for _ in range(m):
        a, b = integers(next(lines), 2)
        require(1 <= a <= n and 1 <= b <= n and a != b and b not in adj[a], '依赖边')
        adj[a].add(b)
        degree[b] += 1
    queue = [u for u in range(1, n+1) if not degree[u]]
    for u in queue:
        for v in adj[u]:
            degree[v] -= 1
            if not degree[v]:
                queue.append(v)
    require(len(queue) == n, '依赖环')
    for _ in range(n):
        left, right = integers(next(lines), 2)
        require(1 <= left <= right <= n, '位置窗口')
    require(next(lines, None) is None, '多余输入')


def main():
    root = Path(__file__).resolve().parent
    with (root/'profiles.csv').open() as f:
        sizes = {f"{int(x['point']):02}": int(x['n']) for x in csv.DictReader(f)}
    require(len(sizes) == 25, '参数缺失')
    all_hashes = set()
    groups = ['fixed']
    if '--all' in sys.argv:
        groups.extend(f'sibling{i}' for i in range(1, 5))
    with ZipFile(root/'inputs.zip') as z:
        for group in groups:
            seen = set()
            for row in (root/(group+'.sha256')).read_text().splitlines():
                digest, name = row.split()
                path = Path(name)
                require(path.stem in sizes and path.stem not in seen, name)
                raw = z.read(name) if group == 'fixed' else (root/path).read_bytes()
                require(hashlib.sha256(raw).hexdigest() == digest and digest not in all_hashes, name)
                check(raw, sizes[path.stem])
                seen.add(path.stem)
                all_hashes.add(digest)
            require(len(seen) == 25, group)
            print(group, '25 份输入通过格式、数值、依赖图与哈希检查', flush=True)


if __name__ == '__main__':
    main()
