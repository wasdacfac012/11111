"""根据冻结参数重建本轮 25 例。脚本不读比赛记录和求解器得分。"""
import csv
import os
import subprocess
import tempfile
from pathlib import Path
from zipfile import ZipFile
from bench import SCORER, sha
from models import make, rescale

def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))

def main():
    os.chdir(Path(__file__).resolve().parent)
    if sha('local_scorer.cpp') != SCORER:
        raise ValueError('评分器校验失败')
    if not Path('local_scorer').exists():
        subprocess.run(['g++', '-std=c++17', '-O3', 'local_scorer.cpp', '-o', 'local_scorer'], check=True)
    rows = load('parameters.csv')
    profiles = load('profiles.csv')
    expected = {item.split()[1]:item.split()[0] for item in Path('fixed.sha256').read_text().splitlines()}
    assert len(profiles) == len(rows) == len(expected) == 25
    with tempfile.TemporaryDirectory(dir='.') as root:
        for i,(profile,params) in enumerate(zip(profiles,rows),1):
            assert i == int(profile['point']) == int(params['point'])
            name = f'{i:02}.in'
            tmp = Path(root) / name
            make(profile,profile['model'],tmp)
            for value in [profile['factor'], params['first_scale'], params['second_scale']]:
                factor = float(value)
                if factor != 1.:
                    rescale(tmp,tmp,factor)
            header,body = tmp.read_bytes().split(b'\n',1)
            tmp.write_bytes(header.rsplit(b' ',1)[0] + b' ' + params['budget'].encode() + b'\n' + body)
            target = Path('validation') / name
            if expected[target.as_posix()] != sha(tmp):
                raise ValueError(f'{name} 重建结果不符')
            if target.exists() and sha(target) != sha(tmp):
                raise FileExistsError(f'{target} 已有不同内容，拒绝覆盖')
        Path('validation').mkdir(exist_ok=True)
        for tmp in Path(root).glob('*.in'):
            target = Path('validation') / tmp.name
            if not target.exists():
                target.write_bytes(tmp.read_bytes())
    if not Path('inputs.zip').exists():
        with ZipFile('inputs.zip','x',compression=8,compresslevel=5) as archive:
            for name in sorted(expected):
                archive.write(name)
    print('25 个输入的 SHA-256 全部匹配')

if __name__ == '__main__':
    main()
