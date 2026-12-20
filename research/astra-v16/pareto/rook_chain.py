"""Generate the equal-work or timed multi-chain transfer from project V15a."""
import sys
from pathlib import Path
def make(text):
    i=text.index('namespace fused_part3 {')
    j=text.index('vector<int> invoke(double budget',i)
    s=text[i:j]
    table=Path(__file__).with_name('rook.inc').read_text().split('    float rowCondition(')[0]
    sub=Path(__file__).with_name('chainmatch.inc').read_text().replace('/* table-code */',table)
    def change(old,new):
        nonlocal s
        assert s.count(old)==1,old
        s=s.replace(old,new)
    change('struct Explore{',sub+'''\nstruct Explore{
      const ChainMatch *extra=nullptr;
      inline float moveDelta(const Cut&q,int x)const{
         return extra?extra->change(q,x):0;
      }''')
    change('float toll[K],value[2];','float toll[K],value[2],mass=0;')
    change('float gate=threshold;', 'float gate=threshold-parent.mass;')
    change('float value=batch.score[a],key=batch.key[a];','float value=batch.score[a],key=batch.key[a]+parent.mass+moveDelta(parent.q,x);')
    change('state.q=entry.q;state.carry=entry.carry;', 'state.q=entry.q;state.carry=entry.carry;state.mass=parent.mass+moveDelta(parent.q,x);')
    change('for(int phase=0;phase<rounds;phase++){','std::unique_ptr<ChainMatch> pairModel[2];for(int phase=0;phase<rounds;phase++){')
    change('      auto& d=*model[reverse];','''      auto& d=*model[reverse];
      if(extraMode&&!pairModel[reverse]){
          auto q=make_unique<ChainMatch>();q->build(d);
          if(extraMode==1)q->project(d,d.cold);
          pairModel[reverse]=move(q);
      }''')
    change('auto stage=make_unique<Explore>();','auto stage=make_unique<Explore>();if(extraMode==2)stage->extra=pairModel[reverse].get();')
    change('   Options o;\n   configure(o,argc,argv);','''   Options o;
   configure(o,argc,argv);
   extraMode=argc>4?atoi(argv[4]):2;
   if(argc>5){o.width=atoi(argv[5]);o.passes=1;o.freeEnd=0;}
   o.diag=1;''')
    return '#include <bits/stdc++.h>\n#include <immintrin.h>\nusing namespace std;\nint extraMode=0;\n'+s+'''
}
int main(int argc,char**argv){
 using namespace fused_part3;
 routing::AstraTextReader f;if(!f.load()||!f.finish())return 2;
 int ret=entry(argc,argv);if(ret)return ret;
 for(int x:routing::ans)cout<<x+1<<" ";cout<<"\\n";return 0;
}
'''
if __name__=='__main__':Path(sys.argv[2]).write_text(make(Path(sys.argv[1]).read_text()))
