from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'check.cpp').read_text().replace('"compact.hpp"','"profile.hpp"')
s=s.replace('int width,donors;','int width,donors;long long cells=0;')
s=s.replace('double ans[2]{};Seq p=q;','''double ans[2]{};Seq p=q;
   assert(t->F.profile(donors,400)&&t->B.profile(donors,400));
   double f[2][9][9];
   for(auto &q:f)for(auto&w:q)fill_n(w,9,-1.e100);
   auto note=[&](int dir,double z){
      int last=n;for(int y:p)f[dir][last][y]=max(f[dir][last][y],z),last=y;
      f[dir][last][n]=max(f[dir][last][n],z);
   };''')
s=s.replace('if(accepts(p))ans','if(accepts(p))note(0,score),ans').replace('if(accepts(r))ans','if(accepts(r))note(1,score),ans')
s=s.replace('   assert(abs(ans[0]', '''   for(int dir=0;dir<2;dir++)for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j&&j!=(i+1)%(n+1)){
      ++cells;double h=dir?t->B.force[i][j]:t->F.force[i][j];
      assert(fabs(h-f[dir][i][j])<1.e-6);
   }
   assert(abs(ans[0]''')
s=s.replace('joined_positive\\n','joined_positive forced_cells\\n').replace("<<middle<<'\\n'", "<<middle<<' '<<cells<<'\\n'")
(here/'verify_profile.cpp').write_text(s)
