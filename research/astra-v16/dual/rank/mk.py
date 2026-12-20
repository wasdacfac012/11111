from pathlib import Path
s=Path('../../open/chain0.cpp').read_text().replace('   void finishStats(){',Path('rank.inc').read_text()+'   void finishStats(){')
for x,y,b,i in [('x','y','b','j'),('y','x','a','i')]:
    f=f'-tau[{x}][{y}]+vertex[{x}][{b}].phi[group[{b}][{i}]]'
    assert s.count(f)==1
    s=s.replace(f,f+f'+(Hard?0:mail[{x}][id({b},{i})])')
s=s.replace('if(z<1.e-9f)return;', 'countLaw[x][id(axisB,j)]=z;\n            if(z<1.e-9f)return;')
s=s.replace('      for(int t=0;t<=opt.iters;t++){','''      auto kernel=make_unique<Rank>();
#ifdef DEVELOPMENT
      if(getenv("RANKMODEL"))kernel->version=atoi(getenv("RANKMODEL"));
#endif
      for(int t=0;t<=opt.iters;t++){''')
s=s.replace('         finishStats();','''         finishStats();
         if(t!=opt.iters)kernel->solve(*this,t);''')
Path('rank.cpp').write_text(s)
