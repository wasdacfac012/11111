from pathlib import Path
s=Path('chain0.cpp').read_text()
s=s.replace('   float inconsistency(',Path('source.inc').read_text()+'   float inconsistency(')
s=s.replace('            if(i<na)flux','''            if(i<na&&j<nb&&Store){
               double soft=1./(1.+exp(clamp(double(h.b-h.a)/opt.thermal,-40.,40.)));
               source.record(x,y,h.pa,h.pb,tau[x][y]<Forbidden*.5f,tau[y][x]<Forbidden*.5f,soft);
            }
            if(i<na)flux''')
s=s.replace('      endpoint(cold,opt.price);','      source.prepare(*this);endpoint(cold,opt.price);')
s=s.replace('            for(;active;active&=active-1){','''            double probabilities[K];bool prepared=false;
            for(;active;active&=active-1){''')
s=s.replace('                  float v=o.strength==2?', '''                  if(!prepared){d.source.base(parent.heads,d.m,probabilities);prepared=true;}
                  double prob=d.source.advance(parent.heads,d.m,probabilities,a,d.after[x]);
                  key+=o.proj*o.thermal*float(log(clamp(prob,1.e-12,1.)));
                  float v=o.strength==2?''')
Path('chain17.cpp').write_text(s)
