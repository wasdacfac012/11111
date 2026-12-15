"""逐项核验固定输入的得分上界，不运行求解器，不修改评分器。"""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
from decimal import Decimal
import json
import subprocess

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent
SCORER = 'b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e'
FROZEN = '207ae43efbbe437f1a9acd1dc4381fd6d15b2ed1e9801195ef30f7a2efc0ab98'

def inputs():
    if sha256((BASE/'local_scorer.cpp').read_bytes()).hexdigest() != SCORER:
        raise ValueError('评分器与冻结版本不同')
    files = (BASE/'fixed.sha256').read_bytes()
    if sha256(files).hexdigest() != FROZEN:
        raise ValueError('固定输入列表有变动')
    for line in files.decode().splitlines():
        key, filename = line.split()
        path = BASE/filename
        if sha256(path.read_bytes()).hexdigest() != key:
            raise ValueError(path)
        yield path

def arguments(path):
    with path.open() as source:
        n = int(source.readline().split()[0])
        total = sum(int(Decimal(source.readline().split()[0])*1000) for _ in range(n))
    key = path.stem
    tangent = json.loads((ROOT/'tangents.json').read_text()).get(key)
    if tangent is not None:
        return 'dense', str(tangent)
    return 'relax', str(ROOT/'coefficients'/f'{n}.{total}.txt')

def check(binary, path):
    solver, arg = arguments(path)
    with path.open('rb') as src:
        result = subprocess.check_output([binary/solver, arg], stdin=src)
    return int(result)

def verify():
    paths = list(inputs())
    if len(paths) != 25 or len(set(paths)) != 25:
        raise ValueError('需要全部 25 个输入')
    with TemporaryDirectory() as folder:
        binary = Path(folder)
        for kind in ('dense','relax'):
            subprocess.run(['g++','-std=c++17','-O3','-ftrapv',ROOT/(kind+'.cpp'),
                            '-o',binary/kind], check=True)
        total = 0
        for path in paths:
            upper = check(binary, path)
            print(path.stem, Decimal(upper)/1000000, flush=True)
            total += upper
        print('全部 25 例的分数上界之和', Decimal(total)/1000000)
        if total >= 915000000:
            raise ValueError('尚不能排除 915 分')

if __name__ == '__main__':
    verify()
