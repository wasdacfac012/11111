from pathlib import Path
src=Path('../../scratch/Astra_research/comparison_sources/V15a_survival.cpp').read_text()
src=src.split('namespace fused_part1 {',1)[1].split('vector<int> invoke',1)[0]
src='#include <bits/stdc++.h>\n'+src+'int main('+Path('emit.cpp').read_text().rsplit('int main(',1)[1]
src=src.replace('clamp(atof(argv[2]),.01,4.12)','atof(argv[2])')
src=src.replace(' for(int t=0;t<9;t++){',''' 
#ifndef REP
#define REP 9
#endif
 for(int t=0;t<REP;t++){''')
Path('flat0.cpp').write_text(src)
a=src.index('    // Delete an assigned row')
b=src.index('    alignas(64) float votes',a)
src=src[:a]+Path('inherit.inc').read_text()+'''
    inline float colCondition(int pos,int,int j,const Mask &m)const{
       return reduced(pos,j,m);
    }
'''+src[b:]
src=src.replace('prepareFlow();adjustRows();','prepareFlow();adjustRows();fill_n(r0[0].in,n+1,1.f);')
Path('flat1.cpp').write_text(src)
