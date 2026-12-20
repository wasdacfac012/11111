from pathlib import Path
s=Path('path2.cpp').read_text()
s=s.replace('struct Search:Board{',Path('support.inc').read_text()+'\nstruct Search:Board{\n Support support;')
s=s.replace('    after[k][0]=after[k][1]=0;','    if(!support.run(*this,chosen)){++prunes;return;}\n    after[k][0]=after[k][1]=0;')
s=s.replace('(chosen[curr]>=0&&chosen[curr]!=y)||(prev>=0&&chosen[prev]>=0&&chosen[prev]!=x)','(support.forced[curr]>=0&&support.forced[curr]!=y)||(prev>=0&&support.forced[prev]>=0&&support.forced[prev]!=x)')
Path('choices.cpp').write_text(s)
s=Path('check_path.cpp').read_text().replace('path.cpp','choices.cpp')
s=s.replace(' int tests=0,',' int partial=0,supported=0;\n int tests=0,')
s=s.replace('    improvements+=','''    mt19937_64 rs(n*1000+rep);
    for(int tt=0;tt<16;++tt){
       int cs[N],allow[N]={},m0=0,m1=0;
       for(int i=0;i<v.k;i++){
         cs[i]=int(rs()%4)-2;if(cs[i]<0)cs[i]=-1;
         if(cs[i]==0)m0|=1<<i;
         if(cs[i]==1)m1|=1<<i;
       }
       bool poss=false;
       for(int m=0;m<(1<<v.k);m++){
          if((m&m0)||(m&m1)!=m1)continue;
          int f[N];for(int i=0;i<v.k;i++)f[i]=m>>i&1;
          if(v.realize(f).empty())continue;
          poss=true;for(int i=0;i<v.k;i++)allow[i]|=1<<f[i];
       }
       ++partial;assert(v.support.run(v,cs)==poss);
       if(poss)for(int i=0;i<v.k;i++){
           int z=v.support.forced[i];
           ++supported;assert((z<0?3:1<<z)==allow[i]);
       }
    }
    improvements+=''')
s=s.replace('<<" cutoffs "', '<<" partial "<<partial<<" domains "<<supported<<" cutoffs "')
Path('check_choices.cpp').write_text(s)
