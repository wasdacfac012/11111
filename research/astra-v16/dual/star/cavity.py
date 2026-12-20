from pathlib import Path
s=Path('../../open/chain0.cpp').read_text()
s=s.replace('   void finishStats(){',Path('cavity.inc').read_text()+'   void finishStats(){')
s=s.replace('            supply[x]+=u+v;', '''            chargeClaims(x,y,axisB,u);chargeClaims(x,w,axisB,v);
            supply[x]+=u+v;''')
s=s.replace('         finishStats();', '''         finishStats();
         claimOut.collect(*this);claimIn.collect(*this);''')
s=s.replace('penalty[x][y]=opt.chronology*min(5.f,d);','penalty[x][y]=opt.chronology*min(5.f,d)+correction(x,y);')
Path('cavity.cpp').write_text(s)
