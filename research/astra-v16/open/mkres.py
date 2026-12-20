from pathlib import Path
src=Path('emit.cpp').read_text()
start=src.index('    // Bidirectional elimination.')
end=src.index('    bool run(',start)
src=src[:start]+Path('occupancy.inc').read_text()+src[end:]
start=src.index('    auto vv=bestSol;')
end=src.index('   if(m->Dhi',start)
src=src[:start]+src[end:]
src=src.replace('makeLayer(t);if(prediction)nextFields(t);','makeLayer(t);reservations(t);if(prediction)nextFields(t);')
src=src.replace('float score=x.score+pressure(x.rem);','float score=x.score+pressure(x.rem);auto tickets=booking(x.rem);')
src=src.replace('if(prediction&&t+1<n)cost+=continuation(x.rem,j);', 'cost+=extra(tickets,j);if(prediction&&t+1<n)cost+=continuation(x.rem,j);')
Path('reserve.cpp').write_text(src)
