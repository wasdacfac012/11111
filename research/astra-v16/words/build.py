from pathlib import Path
import sys
def patch(s):
 a=s.index('    bool fb(bool finish,double pressure)')
 b=s.index('    alignas(64) double overlap',a)
 s=s[:a]+Path(__file__).with_name('trie.inc').read_text()+'\n'+s[b:]
 s=s.replace('}else pairPrior();','}else pairPrior();\n        chooseWords();')
 a=s.index('           double norm=0;',s.index('    void prepareFlow()'))
 b=s.index('           if(norm<',a)
 s=s[:a]+'           double norm=factor[t+1];\n'+s[b:]
 s=s.replace('       rebalance();','       for(int i=0;i<n;i++)for(int j=0;j<n;j++)pairmass[i][j]=max(0.,pairmass[i][j]+adjustPair[i][j]);\n       rebalance();')
 assert s.count('chooseWords();')==1
 return s
if __name__=='__main__':
 src=Path('../v16b/Astra_V16b.cpp').read_text()
 src=src[src.index('// Standalone full-window branch.'):];src=src[:src.index('vector<int> invoke')]
 if 'stock' not in sys.argv:src=patch(src)
 src=src.replace('trial<40','trial<1')
 h=Path('../open/build.py').read_text().split("main='''")[1].split("'''")[0]
 h=h.encode().decode('unicode_escape')
 Path(sys.argv[1]).write_text('#include <bits/stdc++.h>\n'+src+h)
