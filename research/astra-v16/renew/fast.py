from pathlib import Path
s=Path('Renew.cpp').read_text()
a=s.index('    void renewal(')
b=s.index('    bool solveField(',a)
s=s[:a]+'    double betaRenew=.65;\n'+s[b:]
s=s.replace('renewal(q);','betaRenew=q;').replace('    void prepareFlow()',Path('fast.inc').read_text()+'    void prepareFlow()').replace('        prepareFlow();','        prepareFlow();rebuild(betaRenew);')
assert s.count('rebuild(betaRenew)')==1
Path('Fast.cpp').write_text(s)
