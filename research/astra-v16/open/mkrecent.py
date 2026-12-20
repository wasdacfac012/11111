from pathlib import Path
s=Path('chain13.cpp').read_text()
s=Path('recency.hpp').read_text().replace('#pragma once','')+s[s.index('};'+'\n}',s.index('double ratio('))+4:]
s=s.replace('posterior::Junction<N>','posterior::Recent<N>')
i=s.index('            if(i<na&&j<nb&&Store)markov.enter')
j=s.index('            if(i<na)flux',i)
s=s[:i]+'''            if(i<na&&j<nb&&Store){
               auto prob=[&](int last){
                  double left=h.a+(last<n?bonus[last][x]:0.f);
                  double right=h.b+(last<n?bonus[last][y]:0.f);
                  return 1./(1.+exp(clamp((right-left)/opt.thermal,-40.,40.)));
               };
               int xa=i?at[a][i-1]:n,yb=j?at[b][j-1]:n;
               markov.enter(x,y,prob(i?xa:yb),prob(j?yb:xa));
            }
'''+s[j:]
Path('chain14.cpp').write_text(s)
