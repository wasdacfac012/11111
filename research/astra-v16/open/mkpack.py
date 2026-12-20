from pathlib import Path
s=Path('chain0.cpp').read_text()
p=Path('triangleflow.hpp').read_text().replace('#pragma once','')
p=p[:p.index('       for(int i=0;i<=a;i++)for(int j=0;j<=b;j++){')]+p[p.index('       return Z;'):]
s=p+s.replace('   float inconsistency(',Path('pack.inc').read_text()+'   float inconsistency(')
s=s.replace('            if(i<na)flux','''            if(i<na&&j<nb&&Store)markov.enter(x,y,h.pa,h.pb,tau[x][y]<Forbidden*.5f,tau[y][x]<Forbidden*.5f);
            if(i<na)flux''')
s=s.replace('         finishStats();','''         finishStats();
         if(t==opt.iters)pack(until);''')
s=s.replace('float value=batch.score[a],key=batch.key[a];','''float delta=d.change(parent.q,a);
               float value=batch.score[a]+delta,key=batch.key[a]+delta;''')
Path('chain13.cpp').write_text(s)
