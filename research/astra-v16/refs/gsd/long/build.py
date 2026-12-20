"""Generate accelerated primal and independent inverse check from the companion ledger code."""
from pathlib import Path
from sys import argv
D=Path(__file__).resolve().parent
A=D.parents[2]/'tight'
dest=Path(argv[1])
dest.mkdir(exist_ok=True)
def patch(s,old,new):
    if s.count(old)!=1:raise ValueError('source mismatch '+old)
    return s.replace(old,new)
ledger=(A/'ledger.hpp').read_text().replace('constexpr int K=40;', 'constexpr int K=96;').replace('++nz<=12000','++nz<=24000')
(dest/'ledger.hpp').write_text(ledger)
(dest/'common.hpp').write_text((A/'common.hpp').read_text())
prep="""
int tail[K+1][Max];
void buildTail(bool forward){
    for(int h=1;h<=k;++h){
        fill_n(tail[h],n+1,lim);
        for(int i=0;i<=n;++i)for(auto &e:out[i]){
            int from=forward?i:e.y,to=forward?e.y:i;
            tail[h][from]=min(tail[h][from],tail[h-1][to]+e.c+anchor[e.y]);
        }
    }
}
"""
s=(A/'grow.cpp').read_text()
s=patch(s,'void grow(int depth,int paid){',prep+'void grow(int depth,int paid,int current){')
s=patch(s,'if(seen[y]||paid+e.c+anchor[y]>=lim)continue;', 'int rem=tail[k-depth-1][y];\n   if(seen[y]||current+e.c+anchor[y]+rem>=lim)continue;')
s=patch(s,'if(total>=lim)continue;','if(total+rem>=lim)continue;')
s=patch(s,'grow(depth+1,next);','grow(depth+1,next,int(total));')
s=patch(s,'void generate(){','void generate(){\n buildTail(true);')
s=patch(s,'grow(0,0);','grow(0,0,0);')
s=s.replace("{c,id(u),id(v)}","{c,id(u),id(v),{}}")
s=s.replace('ensure(++card<=300000','ensure(++card<=240000')
(dest/'grow.cpp').write_text(s)
s=(D.parent/'span.cpp').read_text().replace('#include "../../tight/ledger.hpp"','#include "ledger.hpp"')
(dest/'gsd.cpp').write_text((D.parent/'gsd.cpp').read_text())
s=patch(s,'void backwards(int depth,int fixedCost,int uncertified){',prep+'void backwards(int depth,int fixedCost,int uncertified,int current){')
s=patch(s,'if(vis[from])continue;', 'int rem=tail[k-depth-1][from];\n    if(vis[from]||current+arc->c+anchor[to]+rem>=lim)continue;')
s=patch(s,'if(lower>=lim)continue;','if(lower+rem>=lim)continue;')
s=patch(s,'backwards(depth+1,cost,uncertified+phi[to]);','backwards(depth+1,cost,uncertified+phi[to],int(lower));')
s=patch(s,'   L total=0;','   L total=0;buildTail(false);')
s=patch(s,'backwards(0,0,0);','backwards(0,0,0,0);')
(dest/'span.cpp').write_text(s)
