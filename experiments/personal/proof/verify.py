"""检查个人固定组的上界，仅读取冻结输入和系数。"""
from pathlib import Path
from hashlib import sha256
import subprocess
from zipfile import ZipFile
from tempfile import TemporaryDirectory
from decimal import Decimal
import json

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
FROZEN = 'c84a0f87bca8b90df90488f5e99916472acdc06e09e01c1e867bc73d3d17d274'
SCORER = 'b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e'


def hashed(data, expected):
    if sha256(data).hexdigest() != expected:
        raise ValueError('文件不符合固定清单')
    return data


def main():
    hashed((BASE/'local_scorer.cpp').read_bytes(), SCORER)
    lines = hashed((BASE/'fixed.sha256').read_bytes(), FROZEN).decode().splitlines()
    params = json.loads((HERE/'params.json').read_bytes())
    if len(lines) != 25 or set(params) != {f'{i:02}' for i in range(1,26)}:
        raise ValueError('需使用完整 25 例')
    with TemporaryDirectory() as folder, ZipFile(BASE/'inputs.zip') as archive:
        work = Path(folder)
        for program, path in [('assign', HERE/'assign.cpp'),
                              ('chain', HERE/'chain.cpp'),
                              ('dense', BASE.parent/'standard/proof/dense.cpp')]:
            subprocess.run(['g++','-O3','-std=c++17','-ftrapv',path,'-o',work/program], check=True)
        total = 0
        for line in lines:
            h, f = line.split()
            case = Path(f).stem
            raw = hashed(archive.read(f), h)
            scheme, k = params[case]
            if scheme == 'dense' and int(k) > 0:
                cmd = [work/'dense', str(k)]
            elif scheme == 'chain' and int(k)>0:
                cmd = [work/'chain', str(k), HERE/'coefficients'/f'{case}.chain']
            elif scheme == 'assign' and 1 <= k <= 32:
                cmd = [work/'assign', HERE/'coefficients'/f'{case}.txt', str(k)]
            else:
                raise ValueError(case)
            amount = int(subprocess.check_output(cmd, input=raw))
            print(case, Decimal(amount)/1000000, flush=True)
            total += amount
        print('个人固定组总分上界', Decimal(total)/1000000)


if __name__ == '__main__':
    main()
