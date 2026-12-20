from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text()
mode=sys.argv[3]
def modify(old,new):
    global s
    assert s.count(old)==1,old
    s=s.replace(old,new)
if mode=='future':
    modify('double slack[2*M];fill_n(slack,nc,1.);', 'double slack[2*M],alpha[2*M]{};fill_n(slack,nc,1.);')
    modify('slack[e.x]-=e.p;slack[e.y]-=e.p;', '''slack[e.x]-=e.p;slack[e.y]-=e.p;
          alpha[e.x]-=.5*log1p(-e.p);alpha[e.y]-=.5*log1p(-e.p);''')
    modify('for(int mask=0;mask<=full;mask++)\n            T.diff[T.offset[c]+mask]=float(log(z[mask]*z[full^mask]/z[full]));','''double scale=log(z[full]);
          for(int v:group)scale+=alpha[v]+log(slack[v]);
          vector<double> amount(full+1);
          for(int mask=1;mask<=full;mask++){
             int x=group[__builtin_ctz(mask)];
             amount[mask]=amount[mask&(mask-1)]+alpha[x]+log(slack[x])-scale/size;
          }
          for(int mask=0;mask<=full;mask++)
            T.diff[T.offset[c]+mask]=float(log(z[mask])+amount[mask]);''')
elif mode=='rank':
    modify('if(norm<1.e-150)continue;', 'layerNorm[t]=norm;if(norm<1.e-150)continue;')
    modify('prepareRook();startFlow.value=0;', 'prepareRook();prepareDates();startFlow.value=0;')
    modify('    void prepareRook()',Path(__file__).with_name('rookrank.inc').read_text()+'    void prepareRook()')
    modify('makeLayer(t);','dateAdvance(t+1);makeLayer(t);')
else:raise ValueError(mode)
Path(sys.argv[2]).write_text(s)
