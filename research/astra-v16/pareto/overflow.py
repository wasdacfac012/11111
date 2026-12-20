from pathlib import Path
import sys
p=Path(__file__).with_name('rook.cpp').read_text()
def change(a,b):
    global p
    assert p.count(a)==1,a
    p=p.replace(a,b)
change('    void prepareRook(){',Path(__file__).with_name('overflow.inc').read_text()+'    void prepareRook(){')
change('T.weak[i].clear();','T.weak[i].clear();external[i].clear();')
change('T.nc=0;T.diff.clear();','''for(auto e:edges)if(head[e.x]!=head[e.y]){
          external[e.x].emplace_back(e.y,e.p);external[e.y].emplace_back(e.x,e.p);
       }
       copy_n(slack,nc,loose);T.nc=0;T.diff.clear();''')
change('T.id[group[j]]=1<<j;','T.id[group[j]]=1<<j,indexInGroup[c][j]=group[j];')
change('prepareRook();startFlow.value=0;','prepareRook();original=T.diff;startFlow.value=0;')
change('            makeLayer(t);','            if(t&&t%max(1,(n+15)/16)==0)refreshRook();\n            makeLayer(t);')
if 'one' in sys.argv[2:]:change('for(int t=0;t<9;t++){','for(int t=0;t<1;t++){')
Path(sys.argv[1]).write_text(p)
