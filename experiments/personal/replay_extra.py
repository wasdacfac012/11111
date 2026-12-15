"""按预先确定的输入种子重建独立组，并检查两份存档在原评分器上的结果。"""
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import os
import subprocess
import sys
import shutil

sys.dont_write_bytecode = True
from recheck import SCORER, sha, replay, require


ROOT = Path(__file__).resolve().parent
FROZEN = 'c84a0f87bca8b90df90488f5e99916472acdc06e09e01c1e867bc73d3d17d274'


def check(tag):
    require(tag.startswith('N') and tag[1:].isdigit(), tag)
    folder = ROOT/'independent'/tag
    ref = (folder/'baseline.txt').read_text().strip()
    require(ref.startswith('N') and ref[1:].isdigit(), ref)
    require(sha(ROOT/'fixed.sha256') == FROZEN, '冻结输入清单')
    require(sha(ROOT/'local_scorer.cpp') == SCORER, '原评分器')
    code = ROOT/'archive'/(tag+'.cpp')
    key = sha256((sha(code)+FROZEN).encode('ascii')).hexdigest()
    seed = int(key[:12], 16) + 1000000
    expected = (folder/'validation.sha256').read_bytes()
    old = {line.split()[0] for line in (ROOT/'fixed.sha256').read_bytes().splitlines()}
    new = {line.split()[0] for line in expected.splitlines()}
    require(len(old) == len(new) == 25 and old.isdisjoint(new), '独立输入')
    with TemporaryDirectory() as temp:
        work = Path(temp)
        for name in ['generate.py', 'profiles.csv']:
            shutil.copyfile(ROOT/name, work/name)
        scorer = work/'local_scorer'
        subprocess.run(['g++', '-std=c++17', '-O3', ROOT/'local_scorer.cpp', '-o', scorer], check=True)
        subprocess.run([sys.executable, 'generate.py', 'validation', str(seed)], check=True,
                       cwd=work, env={**os.environ, 'OPENBLAS_NUM_THREADS': '1'})
        require((work/'validation.sha256').read_bytes() == expected, '重建输入的哈希')
        cases = {p.stem: p for p in (work/'validation').glob('*.in')}
        require(set(cases) == {f'{i:02}' for i in range(1,26)}, '25 例')
        print('独立输入种子', seed)
        os.chdir(folder)
        a = replay(ref, cases, scorer, work/'check.out')
        b = replay(tag, cases, scorer, work/'check.out')
        print('独立组均值差', f'{b-a:+.10f}')


if __name__ == '__main__':
    check(sys.argv[1] if len(sys.argv) > 1 else 'N303')
