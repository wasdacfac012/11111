from pathlib import Path
s=Path('chain0.cpp').read_text()
s=s.replace('struct Explore{',Path('reply.inc').read_text()+'\nstruct Explore{\n   unique_ptr<Schedule> surrogate;')
s=s.replace('      float toll[K],value[2];','      float toll[K],value[2],guide[K];')
s=s.replace('         root.toll[a]=f.charge(d,root.q,x);','''         root.toll[a]=f.charge(d,root.q,x);
         if constexpr(Guided)root.guide[a]=surrogate->charge(d,root.q,x);''')
s=s.replace('template<bool Second>','template<bool Second,bool Proxy=false>')
i=s.index('      auto a=f.next[x];');j=s.index('   static float two',i)
f=s[i:j].replace('s.toll[j]','g[j]')
s=s[:i]+'      const float*g=Proxy?s.guide:s.toll;\n'+f+s[j:]
i=s.index('                  float v=o.strength==2?');j=s.index('                  if(v<=Bad',i)
s=s[:i]+'''                  float v;
                  if constexpr(Guided)v=forecast<false,true>(d,*surrogate,parent,x,0);
                  else v=forecast<false>(d,f,parent,x,0);
'''+s[j:]
s=s.replace('            if(!(i&31)&&k+1<n){','''            if constexpr(Guided){
               auto shift=surrogate->step[x];float extra=surrogate->base[z];
               for(int j=0;j<K;j++){
                  auto v=shift[parent.heads[j]];
                  state.guide[j]=parent.guide[j]+v.delta;
                  extra+=v.add;
               }
               state.guide[a]=extra;
            }
            if(!(i&31)&&k+1<n){''')
s=s.replace('      auto stage=make_unique<Explore>();','''      auto stage=make_unique<Explore>();
      if(previous){
        stage->surrogate=make_unique<Schedule>(*f);
        if(!previous->node.empty()&&sec()<until-.060)
           make_unique<Reply>()->fit(d,*stage->surrogate,*previous);
      }''')
Path('chain5.cpp').write_text(s)
