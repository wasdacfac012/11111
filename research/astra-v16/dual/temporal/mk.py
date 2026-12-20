from pathlib import Path
for src,flat,target in [('accelerate',False,'openTime'),('flat2',True,'flatTime')]:
 s=Path('../../open/'+src+'.cpp').read_text()
 if flat:s='#define TEMPORAL_FLAT\n'+s
 s=s.replace('    void prepareFlow(){',Path('events.inc').read_text()+'\n    void prepareFlow(){')
 marker='           if(norm<1.e-150)continue;'
 a=s.index(marker,s.index('void prepareFlow('))
 s=s[:a]+'           normTime[t]=norm<1.e-150?0:norm;\n'+s[a:]
 s=s.replace('       r0.clear();r0.push_back(startFlow);','       makeEvents();\n       r0.clear();r0.push_back(startFlow);')
 s=s.replace('            makeLayer(t);','            applyEvents(t);makeLayer(t);')
 s=s.replace('        return finish();','''#ifdef TRACE
        cerr<<"temporal changes="<<changedRows<<" states="<<changedCells<<"\\n";
#endif
        return finish();''')
 Path(target+'.cpp').write_text(s)
