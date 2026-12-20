from pathlib import Path
s=Path('chain0.cpp').read_text()
marker='      }\n      return grid[0][0].val;'
assert s.count(marker)==1
Path('chain2.cpp').write_text(s.replace(marker,Path('cutpost.inc').read_text()+marker))
s=s.replace('   void finishStats(){',Path('triangle.inc').read_text()+'   void finishStats(){')
s=s.replace('h.a=relax(c,x,after[x],y,h.ra)-tau[x][y]', 'h.a=relax(c,x,after[x],y,h.ra)-tau[x][y]-(Hard?0:pendingTax[x][y])').replace('h.b=relax(c,y,x,after[y],h.rb)-tau[y][x]', 'h.b=relax(c,y,x,after[y],h.rb)-tau[y][x]-(Hard?0:pendingTax[y][x])')
s=s.replace('mean[x][axisB]+=j*z;', 'if(j<l[axisB])before[x][at[axisB][j]]+=z;mean[x][axisB]+=j*z;')
s=s.replace('         finishStats();','''         finishStats();
         if(t!=opt.iters)strengthen();
#if defined(LIMITWORK)
         if(t==opt.iters)cerr<<"separated="<<cycleCount<<" packed="<<cycleSelected<<" descent="<<eliminated<<"\\n";
#endif''')
Path('chain3.cpp').write_text(s)
