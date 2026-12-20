from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text()
start=s.index('namespace fused_part3 {');end=s.index('vector<int> invoke(double budget',start)
s=s[start:end]
s=s.replace('struct Calibration{',Path(__file__).with_name('counter.inc').read_text()+'\nstruct Calibration{')
hook='      f->compile(d);'
assert s.count(hook)==1
s=s.replace(hook,'''      if(previous&&!previous->node.empty()&&sec()+.08<until){
        auto counter=make_unique<Counter>();
        counter->fit(d,*f,*previous);
      }
'''+hook)
s='#include <bits/stdc++.h>\n#include <immintrin.h>\nusing namespace std;\n'+s+'''
}
int main(int argc,char**argv){
 using namespace fused_part3;
 routing::AstraTextReader f;if(!f.load()||!f.finish())return 2;
 int ret=entry(argc,argv);if(ret)return ret;
 for(int x:routing::ans)cout<<x+1<<" ";cout<<"\\n";
}
'''
Path(sys.argv[2]).write_text(s)
