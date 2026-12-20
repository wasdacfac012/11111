from pathlib import Path
s=Path('chain0.cpp').read_text()
s=s.replace('   float inconsistency(',Path('coincide.inc').read_text()+'   float inconsistency(')
s=s.replace('-(hard?0:penalty[x][y]);','-discount[x][y]-(hard?0:penalty[x][y]);')
s=s.replace('h.a=relax(c,x,after[x],y,h.ra)-tau[x][y]', 'h.a=relax(c,x,after[x],y,h.ra)-tau[x][y]+claim[x][id(b,j)]').replace('h.b=relax(c,y,x,after[y],h.rb)-tau[y][x]', 'h.b=relax(c,y,x,after[y],h.rb)-tau[y][x]+claim[y][id(a,i)]')
s=s.replace('            mean[x][axisB]+=j*z;', '            countMass[x][id(axisB,j)]=z;mean[x][axisB]+=j*z;')
s=s.replace('         finishStats();','''         finishStats();
         if(t<opt.iters)separate();
#ifdef LIMITWORK
         if(t==opt.iters)cerr<<"coincide rows="<<added<<" sum="<<priceTotal<<" elapsed="<<sec()<<"\\n";
#endif''')
Path('chain15.cpp').write_text(s)
