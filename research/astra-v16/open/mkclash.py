from pathlib import Path
s=Path('chain0.cpp').read_text()
s=s.replace('   float inconsistency(',Path('clash.inc').read_text()+'   float inconsistency(')
s=s.replace('      domains();','      domains();clash.init(*this);')
s=s.replace('      if(match&&opt.chronology!=0)for','      if(match)clash.rebuild(*this);\n      if(match&&opt.chronology!=0)for')
s=s.replace('penalty[x][y]=opt.chronology*min(5.f,d);','penalty[x][y]=opt.chronology*min(5.f,d)+opt.edgeT*clash.loss(*this,x,y);')
Path('chain11.cpp').write_text(s)
