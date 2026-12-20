from pathlib import Path
import sys
base=Path(sys.argv[1]).read_text()
here=Path(__file__).resolve().parent
def patch(text,x,y):
    assert text.count(x)==1,(x,text.count(x))
    return text.replace(x,y)
if 'order' in sys.argv:
    i=base.index('namespace fused_part1');j=base.index('namespace fused_part2')
    a=base[i:j]
    a=patch(a,'    void makeLayer(int t){',(here/'order.inc').read_text()+'    void makeLayer(int t){')
    a=patch(a,'            target[i]=u[t][i]-future[i];\n        }','            target[i]=u[t][i]-future[i];\n        }\n        orderPrice(t);')
    base=base[:i]+a+base[j:]
if 'gap' in sys.argv:
    base=patch(base,'namespace warm_single {',(here.parent/'open/gap.hpp').read_text()+'\nnamespace warm_single {')
    base=patch(base,' // Only original feasible complete route may leave the program.',''' if(!proof && champion.lo>=0 && routing::freeRun && routing::sec()+.018<limit-.006)
     take(make_unique<gap16::Gap>()->improve(champion.p,limit-.006,seed));
 // Only original feasible complete route may leave the program.''')
if 'flatonly' in sys.argv:
    a=base[base.index('namespace fused_part1'):base.index('vector<int> invoke(double budget')]
    base='#include <bits/stdc++.h>\nusing namespace std;\n'+a+''' }
int main(int argc,char **argv){
 using namespace fused_part1;
 routing::AstraTextReader r;if(!r.load()||!r.finish())return 2;
 int ret=entry(argc,argv); if(ret)return ret;
 for(int j:routing::ans)cout<<j+1<<' ';
 cout<<"\\n";
}
'''
Path(sys.argv[2]).write_text(base)
