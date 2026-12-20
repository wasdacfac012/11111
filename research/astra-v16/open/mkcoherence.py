from pathlib import Path
s=Path('chain0.cpp').read_text()
s=s.replace('struct Explore{',Path('coherence.inc').read_text()+'\nstruct Explore{')
s=s.replace('         double ready=sec();', '''         if(sec()<until-.05)make_unique<RankFit>()->fit(*model[reverse]);
         double ready=sec();''')
assert 'make_unique<RankFit>' in s
Path('chain9.cpp').write_text(s)
