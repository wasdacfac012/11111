"""赛题模拟。沿用上一套生成器的基准字段，新结构从单独的随机流生成。"""
import subprocess
import tempfile

import numpy as np

from generate import build


def make(profile, model, path):
    build(profile, 916127, path)
    if model == 'base':
        return
    if model not in ('region', 'vary', 'stages', 'line'):
        raise ValueError(model)
    g = np.random.default_rng([2467811, int(profile['point'])])
    rows = path.read_bytes().splitlines()
    n, initial, _ = map(int, rows[0].split())
    tasks = np.loadtxt(rows[1:n+1])
    pin, pout = tasks[:, 2:].T.astype('int64')
    u, v, h = g.random((3, n, n))
    category = g.integers(max(4, n//18), size=n)
    group = category[:, None] == category[None, :]
    # 保持与试验阶段相同的随机数顺序。
    length = 4 * pin + g.integers(-300, 301, n)
    window = np.empty((n, 2), dtype=int)
    if model == 'region':
        # 每个任务一个隐含坐标，距离越近时平均收益越高。
        order = g.permutation(n)
        position = np.argsort(order)
        window[:, 0] = np.maximum(1, position+1-g.integers(n//2, n+1, n))
        window[:, 1] = np.minimum(n, position+1+g.integers(n//2, n+1, n))
        pairs = g.integers(0, n, (int(.6*n), 2))
        edges = sorted(set((order[min(x,y)]+1, order[max(x,y)]+1) for x,y in pairs if x != y))
        xy = g.random((n, 2))
        distance = np.sqrt(((xy[:, None] - xy[None, :])**2).sum(-1))
        benefit = .78 * np.exp(-3*distance) + .22*u
        risk = .04 + .54*v + .3*np.minimum(1., distance)
    else:
        length = g.integers(400, 38000, n)
        # 在带噪声的费用排序上拆分多条链，再生成独立的协作类别。
        noise = 5. if model == 'vary' else 2.2
        order = np.argsort(length/pin + g.normal(0, noise, n))
        position = np.argsort(order)
        window[:] = [1, n]
        edges = []
        color = g.integers(0, 6 if model == 'line' else 22, n)
        for key in np.unique(color):
            chain = order[color == key] + 1
            edges.extend(zip(chain, chain[1:]))
        benefit = np.clip(.16*v + .82*u + .28*group, 0, 1)
        risk = .02 + .57*h + .21*(1-benefit)
    price = int((length*pout + pin*(initial + np.cumsum(length[order])[position]-length)).sum())
    budget = int(round(price*float(profile['slack'])))
    np.fill_diagonal(benefit, 0)
    np.fill_diagonal(risk, 0)
    with path.open('w', encoding='ascii', newline='\n') as out:
        print(n, initial, budget, file=out)
        for k in range(n):
            print('%.3f' % tasks[k, 0], length[k], pin[k], pout[k], file=out)
        np.savetxt(out, benefit*100, fmt='%.3f')
        np.savetxt(out, risk, fmt='%.3f')
        print(len(edges), file=out)
        for x,y in edges:
            print(x, y, file=out)
        np.savetxt(out, window, fmt='%d')
    with tempfile.NamedTemporaryFile('w') as f:
        print(*(order+1), file=f)
        f.flush()
        result = subprocess.check_output(['./local_scorer',path,f.name], text=True)
        assert f'cost: {price} / {budget}' in result


def rescale(file, target, factor):
    rows = file.read_bytes().splitlines()
    n = int(rows[0].split()[0])
    for k in range(1+n,1+2*n):
        rows[k] = b' '.join(b'%.3f' % (round(round(float(s)*1000)*factor)/1000) for s in rows[k].split())
    target.write_bytes(b'\n'.join(rows)+b'\n')
