from pathlib import Path
s=Path('chain0.cpp').read_text()
s=Path('triangleflow.hpp').read_text().replace('#pragma once','')+s
s=s.replace('   float inconsistency(','''   posterior::Junction<N> bag;
   float adjustment[N][N]{};
   void transportTriple(double stop){
      if(m<3)return;
      bag.boundary(n);
      for(int a=0;a<m;a++)for(int b=0;b<a;b++)for(int c=0;c<b;c++){
         if(sec()+.02>stop)return;
         bag.fit(n,l[a],l[b],l[c],at[a],at[b],at[c]);
      }
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(axis[x]!=axis[y]){
         adjustment[x][y]=opt.thermal*clamp(bag.ratio(x,y,m),-4.,4.);
      }
#ifdef LIMITWORK
      cerr<<"junction solved="<<bag.solved<<" logp="<<bag.logprob<<" elapsed="<<sec()<<"\\n";
#endif
   }
   float inconsistency(''')
s=s.replace('h.a=relax(c,x,after[x],y,h.ra)-tau[x][y]', 'h.a=relax(c,x,after[x],y,h.ra)-tau[x][y]+(Hard?0:adjustment[x][y])').replace('h.b=relax(c,y,x,after[y],h.rb)-tau[y][x]', 'h.b=relax(c,y,x,after[y],h.rb)-tau[y][x]+(Hard?0:adjustment[y][x])')
s=s.replace('            if(i<na)flux','''            if(i<na&&j<nb&&!Store)bag.enter(x,y,h.pa,h.pb,tau[x][y]<Forbidden*.5f,tau[y][x]<Forbidden*.5f);
            if(i<na)flux''')
s=s.replace('         finishStats();','''         finishStats();
         if(t+1==opt.iters)transportTriple(until);''')
Path('chain12.cpp').write_text(s)
