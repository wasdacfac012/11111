from pathlib import Path
src=Path('emit.cpp').read_text()
start=src.index('    // Bidirectional elimination.')
end=src.index('    bool run(',start)
src=src[:start]+Path('clock.inc').read_text()+src[end:]
src=src.replace('if(prediction)nextFields(t)','if(prediction)predictive(t)')
start=src.index('       alignas(64) double tail[M],z[M],entry=0,exit=0;')
end=src.index('       rebalance();',start)
src=src[:start]+'       for(int i=0;i<=n;i++)copy_n(shadow[i],n+1,pairmass[i]);\n'+src[end:]
start=src.index('    auto vv=bestSol;')
end=src.index('   if(m->Dhi',start)
src=src[:start]+src[end:]
src=src.replace('if(!m->solveField(eta,theta,.65,iterations,deadline-.022))','if(!m->trainClock(eta,theta,.65,iterations,deadline-.022))').replace('m->solveField(eta,theta,pressure,iterations,deadline-.022)','m->trainClock(eta,theta,pressure,iterations,deadline-.022)')
Path('clock.cpp').write_text(src)
