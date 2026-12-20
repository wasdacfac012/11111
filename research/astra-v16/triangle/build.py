from pathlib import Path
import sys
def apply(s):
 s=s.replace('struct Explore{',Path(__file__).with_name('triangle.inc').read_text()+'\nstruct Explore{\n   TripleField tri;')
 k='      auto stage=make_unique<Explore>();'
 assert s.count(k)==1
 s=s.replace(k,k+'\n      stage->tri.setup(d,phase,min(until-.038,sec()+.065));')
 k='float value=batch.score[a],key=batch.key[a];'
 assert s.count(k)==1
 s=s.replace(k,k+'\n               float gap=d.opt.proj*tri.delta(parent.q,a);value+=gap;key+=gap;')
 return s
def single(s):
 s=s[s.index('namespace fused_part3 {'):]
 s=s[:s.index('vector<int> invoke(double budget')]
 return '#include <bits/stdc++.h>\n#include <immintrin.h>\nusing namespace std;\n'+s+'''
}
int main(int argc,char**argv){
 using namespace fused_part3;
 routing::AstraTextReader f;if(!f.load()||!f.finish())return 2;
 int ret=entry(argc,argv);if(ret)return ret;
 for(int x:routing::ans)cout<<x+1<<" ";cout<<endl;
}
'''
if __name__=='__main__':
 s=Path(sys.argv[1]).read_text()
 if 'base' not in sys.argv:s=apply(s)
 if 'all' not in sys.argv:s=single(s)
 Path(sys.argv[2]).write_text(s)
