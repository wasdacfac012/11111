from pathlib import Path
s=Path('../../open/accelerate.cpp').read_text()
s=s.replace('float out[M],in[M];float value;', 'float out[M],in[M],eta[M];float value;')
s=s.replace('r0.clear();r0.push_back(startFlow);','buildMinor();\n       r0.clear();r0.push_back(startFlow);')
a=s.index('    inline float reduced(');b=s.index('    int updates=',a)
s=s[:a]+Path('tree.inc').read_text()+s[b:]
s=s.replace('copy_n(v.in,n+1,u.in);','''copy_n(v.in,n+1,u.in);
       copy_n(v.eta,n+1,u.eta);
       for(auto&t:cycles[j])if(t.alive(m))
          for(int a=0;a<t.l;++a)u.eta[bydue[t.node[a]]]-=t.coef;''')
s=s.replace('grad+=y.w/u.out[y.x]','grad+=u.eta[y.x]*y.w/u.out[y.x]').replace('nw=1.f/grad','nw=u.eta[h]/grad')
s=s.replace('delta=-logf(nw/old)','delta=-u.eta[h]*logf(nw/old)').replace('delta+=logf(u.out[y.x]/den);','delta+=u.eta[y.x]*logf(u.out[y.x]/den);')
s=s.replace('       drift=max(drift', '''       if(j<n){
         for(int i=0;i<n;++i)for(auto&t:cycles[i])if(t.node[0]==due[i]){
            if(!t.alive(m)||find(t.node,t.node+t.l,due[j])!=t.node+t.l)actual+=t.gap;
            else for(int k=0;k<t.l;++k){
              int p=bydue[t.node[k]];
              actual-=t.coef*log(u.in[p]*startFlow.out[p]/u.out[p]);
            }
         }
       }
       drift=max(drift''')
Path('tree.cpp').write_text(s)
