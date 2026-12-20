"""Extract the user-provided V15a flat solver unchanged outside the residual matching model."""
from pathlib import Path
import sys
p=Path(sys.argv[1]).read_text()
if 'rook' in sys.argv[3:]:
    from rook_patch import patch
    p=patch(p)
i=p.index('namespace fused_part1 {'); j=p.index('vector<int> invoke(double budget',i)
p=p[i:j]
if 'one' in sys.argv[3:]:
    p=p.replace('for(int t=0;t<9;t++){','for(int t=0;t<1;t++){')
if 'rook' in sys.argv[3:]:
    pass
elif 'base' not in sys.argv[3:]:
    a=p.index('    // Delete an assigned row and column');b=p.index('    alignas(64) float votes',a)
    p=p[:a]+Path(__file__).with_name(('normalized' if 'normalized' in sys.argv[3:] else 'coupled')+'.inc').read_text()+p[b:]
    p=p.replace('out[M],in[M];float value; Remain(){}','out[M],in[M],u[M],v[M];float value; Remain(){}')
    p=p.replace('startFlow.value=0;', '''for(int i=0;i<=n;i++){
       startFlow.u[i]=startFlow.v[i]=eps;
       for(auto e:outflow[i])startFlow.u[i]+=e.w/startFlow.in[e.x];
       for(auto e:inflow[i]) startFlow.v[i]+=e.w/startFlow.out[e.x];
    }
    startFlow.value=0;''')
    p=p.replace('copyFlow(v.parent,q.last,j,v.cond);','copyFlow(v.parent,q.last,j,v.cond,q.rem);')
p='#include <bits/stdc++.h>\nusing namespace std;\n'+p+'''
}
int main(int argc,char**argv){
 using namespace fused_part1;
 routing::AstraTextReader f;if(!f.load()||!f.finish())return 2;
 int ret=entry(argc,argv);if(ret)return ret;
 for(int x:routing::ans)cout<<x+1<<" ";cout<<"\\n";
}
'''
Path(sys.argv[2]).write_text(p)
