from pathlib import Path
src=Path('../../scratch/Astra_research/comparison_sources/V15a_survival.cpp').read_text()
s=src.split('namespace fused_part3 {',1)[1].split('vector<int> invoke',1)[0]
s='''#include <bits/stdc++.h>
#if defined(__x86_64__)
#include <immintrin.h>
#endif
'''+s+'''
int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader input;
 if(!input.load()||!input.finish())return 2;
 char label[]="auto", time[]="4.03",seed[]="15076213";
 char* v[]={argv[0],label,argc>1?argv[1]:time,argc>2?argv[2]:seed};
 int code=entry(4,v);
 if(!code)for(int j:ans)cout<<j+1<<' ';
 cout<<'\\n';
 cerr<<setprecision(13)<<transport::points(bestSol)<<' '<<sec()<<'\\n';
 return code;
}
'''
s=s.replace('   configure(o,argc,argv);','''   configure(o,argc,argv);
#ifdef LIMITWORK
   o.width=LIMITWORK;o.passes=1;o.freeEnd=0;o.diag=1;end=240;
#endif''')
Path('chain0.cpp').write_text(s)
s=s.replace('struct Statement{',Path('depletion.inc').read_text()+'\nstruct Statement{')
s=s.replace('      f->compile(d);','''      make_unique<Depletion>()->compile(d,*f);
      f->compile(d);''')
Path('chain1.cpp').write_text(s)
