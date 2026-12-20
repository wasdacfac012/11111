from pathlib import Path
s=Path('../../open/chain0.cpp').read_text()
s=s.replace('   void finishStats(){',Path('combine.inc').read_text()+'   void finishStats(){')
s=s.replace('      return grid[0][0].val;', '''      if constexpr(!Hard)saveStar(a,b);
      return grid[0][0].val;''')
s=s.replace('         finishStats();', '''         finishStats();
         combineStar();''')
s=s.replace('penalty[x][y]=opt.chronology*min(5.f,d);','''penalty[x][y]=opt.chronology*min(5.f,d)-bias[x][y];''')
s=s.replace('      endpoint(cold,opt.price);','''      endpoint(cold,opt.price);
#ifdef LIMITWORK
      cerr<<"quadrature_gap="<<starError<<"\\n";
#endif''')
Path('star.cpp').write_text(s)
