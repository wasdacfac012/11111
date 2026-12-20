from pathlib import Path
s=Path('learn.inc').read_text()
s=s.replace('Fit a nonlinear conditional continuation','Fit a signed quadratic conditional continuation').replace('sum of clipped additive features','sum of squared additive features')
s=s.replace('struct FieldNet','struct Quadratic')
s=s.replace('return clamp(v,-1.f,1.f);','return v*v;').replace('return s*.35355339f;', 'return s*.25f;')
s=s.replace('void fit(const Potential&d,const Schedule&f','void fit(const Potential&d,Schedule&f')
s=s.replace('         float delta=(r.y-value(z))*(.2f-.16f*step/amount)*.35355339f/d.m;\n         for(int j=0;j<C;j++)grad.w[j]=fabs(z.w[j])<1.f?(j&1?delta:-delta):0.f;', '''         float norm=.1f;for(float w:z.w)norm+=.25f*w*w;
         float delta=(r.y-value(z))*(.2f-.16f*step/amount)*.5f/(norm*d.m);
         for(int j=0;j<C;j++)grad.w[j]=(j&1?delta:-delta)*z.w[j];''')
s=s[:s.index('      int denom[N]')]+'''      scale=.5f*d.opt.thermal;
      install(d,f);
   }
   static float dot(const Vec&a,const Vec&b){
      float s=0;for(int j=0;j<C;j++)s+=(j&1?1.f:-1.f)*a.w[j]*b.w[j];
      return .25f*s;
   }
   void install(const Potential&d,Schedule&f){
      for(int a=0;a<d.m;a++)for(int j=0;j<d.l[a];j++){
         int x=d.at[a][j],next=d.id(a,j+1);
         Vec delta;
         for(int h=0;h<C;h++)delta.w[h]=embed[next].w[h]-embed[x].w[h];
         float own=value(embed[x])-value(embed[next]);
         f.base[x]+=scale*own;
         for(int b=0;b<d.m;b++)if(b!=a){
            float ref=-2*scale*dot(embed[d.id(b,d.l[b])],delta);
            f.base[x]+=ref;
            for(int t=0;t<d.l[b];t++){
               int y=d.at[b][t];
               f.debit[x][y]+=-2*scale*dot(embed[y],delta)-ref;
            }
         }
      }
   }
};
'''
s=s.replace('Vec embed[D],jump[N],base;', 'Vec embed[D];').replace('   float shift[N]{};','')
s=s.replace('   inline float predict(const Vec&z,int x,int t)const{return scale*(value(sum(z,jump[x]))-shift[t]);}','')
s=s.replace('      vector<int> depth;','').replace('depth.push_back(k);','')
Path('quad.inc').write_text(s)
b=Path('chain0.cpp').read_text().replace('struct Explore{',s+'\nstruct Explore{')
b=b.replace('      f->compile(d);','''      if(previous&&!previous->node.empty()&&sec()<until-.080)
         make_unique<Quadratic>()->fit(d,*f,*previous);
      f->compile(d);''')
Path('chain6.cpp').write_text(b)
