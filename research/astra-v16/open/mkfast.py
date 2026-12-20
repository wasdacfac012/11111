from pathlib import Path
src=Path('inherit.inc').read_text()
src=src.replace('Mask&)const','Mask&)')
src=src.replace('return v.value-logf(v.out[tail]/startFlow.out[tail]);','''float ans=v.value-logf(v.out[tail]/startFlow.out[tail]);
       // This parent is expanded exactly once. Inactivate its tail row so
       // every subsequent gather contributes a neutral factor.
       v.out[tail]=1.e30f;
       return ans;''')
src=src.replace('if(e.x!=n&&m.has(due[e.x]))','').replace('if(y.x!=n&&m.has(due[y.x]))','')
a=src.index('       for(int i=0;i<=n;i++){')
b=src.index('       // Refit only',a)
src=src[:a]+'''       copy_n(v.out,n+1,u.out);copy_n(v.in,n+1,u.in);
       for(auto e:inflow[j])u.out[e.x]-=e.w*c;
'''+src[b:]
src=src.replace('++updates;', '''#ifdef TRACE
           ++updates;
#endif''')
Path('fast.inc').write_text(src)
def fast(source):
 f=Path(source).read_text()
 f=f.replace(Path('inherit.inc').read_text(),src)
 f=f.replace('float out[M],in[M];float value;\n','float out[M],in[M];float value; Remain(){}\n')
 f=f.replace('   cerr<<"updates="<<m->updates<<" drift="<<m->drift<<"\\n";','''#ifdef TRACE
   cerr<<"updates="<<m->updates<<" drift="<<m->drift<<"\\n";
#endif''')
 return f
Path('accelerate.cpp').write_text(fast('inherit.cpp'))
Path('flat2.cpp').write_text(fast('flat1.cpp'))
