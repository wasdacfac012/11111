from pathlib import Path
r=Path(__file__).with_name('route.cpp').read_text()
h=Path(__file__).with_name('hit.cpp').read_text()
h=h[h.index('using D='):h.index('struct Check{')]
h=h.replace('using D=long double;', 'using D=double;')
h=h.replace('vector<Vec> tails;', 'vector<vector<long double>> tails;').replace('tails=make(width,chain.size());','tails.assign(width,vector<long double>(chain.size()));')
h=h.replace(' D value(', ' long double value(').replace('    D y=0;', '    long double y=0;')
h=h.replace('for(D y:hit[x])miss[x]-=y;', '''{
       for(D &y:hit[x]){y=max(y,0.);miss[x]-=y;}
       miss[x]=max(miss[x],1.e-30);
    }''')
body=Path(__file__).with_name('condition.inc').read_text()
r=r.replace('struct Planner{',h+'\nstruct Planner{\n'+body)
r=r.replace('if(loss<best)best=loss,x=j;', 'if(mode>=3)loss-=temperature*message(j,mode);\n          if(loss<best)best=loss,x=j;')
r=r.replace('s.take(q,x);','if(mode>=3)progress[axis[x]]++;s.take(q,x);')
r=r.replace('m->q.setup(mode==2);m->prepare();','m->q.setup(mode>=2);m->prepare();if(mode>=3)m->kernels(mode);')
r=r.replace('cerr<<"links="','cerr<<"chains="<<m->members.size()<<" links="')
Path(__file__).with_name('condition.cpp').write_text(r)
