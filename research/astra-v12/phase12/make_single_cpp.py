#!/usr/bin/env python3
"""Expand project-local quoted includes (not system headers) in the small exact solver.
Run in phase12. The original dependency files are never edited.
"""
from pathlib import Path
import re
def inline(path, stack=()):
    p=path.resolve()
    if p in stack: raise RuntimeError(f"cyclic textual include: {p}")
    out=[]
    for line in p.read_text().splitlines(keepends=True):
        m=re.fullmatch(r'\s*#include\s+"([^"]+)"\s*\n?',line)
        if m:
            c=p.parent/m[1]
            out.append('// BEGIN expanded local include: '+m[1]+'\n')
            out.append(inline(c,stack+(p,)))
            out.append('\n// END expanded local include: '+m[1]+'\n')
        else:out.append(line)
    return ''.join(out)
Path('AstraParetoAnytime_single.cpp').write_text('// Self-contained C++17 small exact/anytime solver (n<=22).\n'+inline(Path('AstraParetoAnytime.cpp')))
Path('AstraChainExact_single.cpp').write_text('// Self-contained C++17 complete narrow-chain exact/anytime solver.\n'+inline(Path('AstraChainExact.cpp')))
