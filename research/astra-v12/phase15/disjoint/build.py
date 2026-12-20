from pathlib import Path
d=Path(__file__).parent
a=Path('old/Astra_V11.cpp').read_text().split('#elif ASTRA_PART == 2')[0]
a=a.replace('    void makeLayer(int t){',(d/'hazard.inc').read_text()+'\n    void makeLayer(int t){',1)
a=a.replace('prepareFlow();adjustRows();Route','prepareFlow();adjustRows();hazards();Route')
a=a.replace('float cost=score+o.factor;','float cost=score+o.factor+float(tau)*hint[t*n+j].correction(x.rem);')
(d/'hit.cpp').write_text(a+'\n#endif\n')
