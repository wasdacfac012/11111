from pathlib import Path
s=Path('chain0.cpp').read_text()
s=s.replace('struct Explore{',Path('learn.inc').read_text()+'\nstruct Explore{\n   FieldNet nn;')
s=s.replace('      float toll[K],value[2];','      float toll[K],value[2];FieldNet::Vec feature;')
s=s.replace('      root.carry=0;','      root.carry=0;root.feature=nn.base;')
s=s.replace('               float value=batch.score[a],key=batch.key[a];','''               float value=batch.score[a],key=batch.key[a];
               if constexpr(Guided)key+=nn.predict(parent.feature,x,k+1);''')
s=s.replace('            state.q=entry.q;state.carry=entry.carry;', '''            state.q=entry.q;state.carry=entry.carry;
            if constexpr(Guided)state.feature=FieldNet::sum(parent.feature,nn.jump[x]);''')
s=s.replace('      auto stage=make_unique<Explore>();','''      auto stage=make_unique<Explore>();
      if(previous&&!previous->node.empty()&&sec()<until-.080)
         stage->nn.fit(d,*f,*previous);''')
Path('chain4.cpp').write_text(s)
