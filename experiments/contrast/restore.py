"""用第二组的 23 例和本组两例恢复完整对照组。"""
from contextlib import contextmanager
import hashlib
import os
from pathlib import Path
from zipfile import ZipFile

@contextmanager
def payload():
    with ZipFile('../calibrated/inputs.zip') as original, ZipFile('changed.zip') as delta:
        changed = set(delta.namelist())
        if changed != {'validation/10.in', 'validation/23.in'}:
            raise ValueError('补丁文件与对照方案不符')
        def read(name):
            return (delta if name in changed else original).read(name)
        yield read

if __name__ == '__main__':
    os.chdir(Path(__file__).resolve().parent)
    with payload() as read:
        folder=Path('validation')
        folder.mkdir(exist_ok=True)
        for line in Path('fixed.sha256').read_text().splitlines():
            digest, name = line.split()
            path=Path(name)
            if path.parent != folder or path.suffix!='.in':
                raise ValueError(name)
            data=read(name)
            if hashlib.sha256(data).hexdigest()!=digest:
                raise ValueError(name)
            if path.exists():
                if path.read_bytes()!=data:
                    raise FileExistsError(path)
            else:
                path.write_bytes(data)
        print('对照组输入已核对')
