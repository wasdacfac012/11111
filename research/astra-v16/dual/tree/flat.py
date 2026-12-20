from pathlib import Path
s=Path('../../open/flat2.cpp').read_text().replace('float out[M],in[M];float value;','float out[M],in[M],square[M];float value;')
s=s.replace('r0.clear();r0.push_back(startFlow);','beginNorm();r0.clear();r0.push_back(startFlow);')
a=s.index('    inline float rowCondition(');b=s.index('    inline float colCondition',a)
s=s[:a]+Path('smooth.inc').read_text()+s[b:]
Path('flatSmooth.cpp').write_text(s)
