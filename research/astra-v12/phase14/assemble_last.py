from pathlib import Path
d=Path(__file__).resolve().parent
s=(d/'rolling_reference_for_cert.cpp').read_text()
# Retain the frozen geometric row enumerator. DP, scoring and certificates below are independent.
s=s[s.index('#define main'):s.index(' // Allocate traces')]
s=s.replace('#include "../old/AstraJoint.cpp"',(d.parent/'old/AstraJoint.cpp').read_text())
s=s[:s.index('vector<A> dp;')]+s[s.index('long double value('):]
s=s.replace('long double value(', 'size_t peakBlock=0;\nlong double value(')
s+=' return true;\n}\n'
t=(d/'rolling_reference_for_cert.cpp').read_text()
s+=t[t.index('inline P decode('):t.index('void reset()')]
(d/'AstraLast.cpp').write_text('// V14 Last-divergence primal and directed certificate. Standalone C++17.\n'+s+(d/'last_main.inc').read_text())
