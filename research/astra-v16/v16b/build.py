import sys,hashlib
from pathlib import Path
from rook_patch import patch
from open_patch import apply
text=Path(sys.argv[1]).read_text()
out=apply(patch(text))
Path(sys.argv[2]).write_text(out)
print(hashlib.sha256(out.encode()).hexdigest())
