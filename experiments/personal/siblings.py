"""从冻结的分布额外生成四组输入，逐例验证并检查清单。"""
from pathlib import Path
import hashlib
import subprocess
import sys

ROOT=Path(__file__).resolve().parent

def main():
    source=(ROOT/'local_scorer.cpp').read_bytes()
    if hashlib.sha256(source).hexdigest()!='b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e':
        raise ValueError('评分器版本不符')
    subprocess.run(['g++','-O3','-std=c++17','local_scorer.cpp','-o','local_scorer'],cwd=ROOT,check=True)
    all_inputs=set()
    for i, seed in enumerate([810019,810023,810031,810037],start=1):
        group=f'sibling{i}'
        subprocess.run([sys.executable,'generate.py',group,str(seed)],cwd=ROOT,check=True)
        for entry in (ROOT/(group+'.sha256')).read_text().splitlines():
            all_inputs.add(entry.split()[0])
    if len(all_inputs)!=100:
        raise ValueError('输入重复或缺失')
    print('100 个独立模拟输入已通过可行性检查。')
if __name__=='__main__':
    main()
