from certdfs_check import generate
from pathlib import Path
import sys
store=Path(sys.argv[1]);store.mkdir(exist_ok=True)
for num,n in enumerate((64,80,100,120,144,176,208)):
    data,merit=generate(96105+num,n,'flat')
    (store/f'F{n:03}.in').write_bytes(data)
