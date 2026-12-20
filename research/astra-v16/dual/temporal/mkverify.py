from pathlib import Path
s=Path('../../open/verifyinherit.cpp').read_text()
s=s[:s.index('#ifdef FAST')]+'''#define TRACE
#ifdef TEST_FLAT
#include "flatTime.cpp"
#else
#include "openTime.cpp"
#endif
'''+s[s.index('#undef main'):]
s=s.replace('w.pairT[j][i]=0.f;', 'w.pairmass[i][j]=w.pairT[j][i]=0.f;')
s=s.replace('w.pairT[j][i]=q;', 'w.pairmass[i][j]=w.pairT[j][i]=q;')
s=s.replace('   vector<int> p(n);','''   for(int i=0;i<n;++i){
      w.lo[i]=0;w.hi[i]=n-1;w.normTime[i]=1.;w.zPrice[i]=1.;
      for(int j=0;j<n;++j){
          w.arcK[i][j]=.2+double(rng()%900)/1000;
          w.expt[i][j]=1.;
          w.fo[i][j]=.001+double(rng()%900)/1000;
          w.ba[i][j]=.001+double(rng()%900)/1000;
      }
   }
   w.makeEvents();
   for(int i=0;i<n;++i){
       vector<float> original;
       for(auto e:w.outflow[i])original.push_back(e.w);
       w.calendar[0].push_back({i,move(original)});
   }
   for(int t=1;t<n;++t)for(auto&e:w.calendar[t]){
       int i=e.row;
       double expected[16]={},sum=0,base=0;
       for(auto r:w.outflow[i]){
          int j=r.x;double x=0,z=0;
          for(int k=0;k<n;++k){
             double v=j==n?(k==n-1):k==n-1?0:w.fo[k][i]*w.arcK[i][j]*w.ba[k+1][j];
             z+=v;if(k>=t)x+=v;
          }
          expected[j]=r.w*x/z;sum+=expected[j];base+=r.w;
       }
       for(size_t a=0;a<e.value.size();++a){
          int j=w.outflow[i][a].x;
          assert(abs(e.value[a]-base*expected[j]/sum)<2.e-5);
       }
   }
   vector<int> p(n);''')
s=s.replace('      int x=n,mask=(1<<n)-1;','      int x=n,mask=(1<<n)-1,t=0;')
s=s.replace('         ++states;', '         ++states;w.applyEvents(t++);')
s=s.replace('<<" max_pre_error "', '<<" changed_rows "<<w.changedRows<<" changed_cells "<<w.changedCells<<" max_pre_error "')
s=s.replace('log(q)-w.r0[0].value','log(q)-w.r0[0].value-w.eps*(n+1)')
Path('verify.cpp').write_text(s)
u=Path('../tree/check_smooth.cpp').read_text().replace('#include "smooth.cpp"','#include "coupled.cpp"')
u=s[:s.index('   w.makeEvents();')].replace('#ifdef TEST_FLAT\n#include "flatTime.cpp"\n#else\n#include "openTime.cpp"\n#endif','#include "coupled.cpp"')+'   w.beginNorm();\n'+s[s.index('   w.makeEvents();'):s.index('         auto&v=w.r0[0];')]+u[u.index('         auto&v=w.r0[0];'):]
u=u.replace('   w.beginNorm();','''   w.beginNorm();
   double origin=0;
   for(int i=0;i<=n;++i)origin+=.5*log(w.denom(w.startFlow.out[i],w.startFlow.square[i])/(w.startFlow.out[i]*w.startFlow.out[i]));''')
u=u.replace('double exact=0;','double exact=-origin;').replace('w.denom(y,sq)/w.denom(w.startFlow.out[i],w.startFlow.square[i])','w.denom(y,sq)/(w.startFlow.out[i]*w.startFlow.out[i])')
u=u.replace('log(q)-w.r0[0].value-w.eps','log(q)-w.r0[0].value-origin-w.eps')
u=u.replace('<<" max_pre_error "', '<<" changed_rows "<<w.changedRows<<" changed_cells "<<w.changedCells<<" max_pre_error "')
Path('verify_coupled.cpp').write_text(u)
