"""检查新输入与上一组的内容差别。"""
from pathlib import Path
import hashlib
from zipfile import ZipFile
from bench import sha
import sys
new=Path('inputs.zip')
old=Path(sys.argv[1] if len(sys.argv)>1 else '../feedback358/inputs.zip')
assert sha(old)=='02e16c73dd3d4b988406b02721a29085ed9c57c006d92be9a205c8df4118b4e8'
with ZipFile(new) as one, ZipFile(old) as two:
    paths=[f'validation/{i:02}.in' for i in range(1,26)]
    assert sorted(one.namelist())==sorted(two.namelist())==paths
    assert one.testzip() is None
    for path in paths:
        left=one.read(path).splitlines()
        right=two.read(path).splitlines()
        n=int(left[0].split()[0])
        assert n==int(right[0].split()[0])
        for start in [1,1+n,1+2*n]:
            assert left[start:start+n]!=right[start:start+n], (path,start)
print('25 例的规模与上一组一致，任务表、收益矩阵和风险矩阵均已重抽。')
