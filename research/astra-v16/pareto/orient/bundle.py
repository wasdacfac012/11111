"""Emit the standalone recovery solver. Does not require a repository checkout to run."""
import re,sys
from pathlib import Path
def inline(f):
 p=f.read_text().replace('#pragma once','')
 return re.sub(r'^#include "([^"]+)"',lambda m:inline(f.parent/m[1]),p,flags=re.M)
Path(sys.argv[1]).write_text(inline(Path(__file__).with_name('seal.cpp')))
