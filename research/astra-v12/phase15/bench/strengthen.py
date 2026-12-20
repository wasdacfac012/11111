from pathlib import Path
s=Path('flat.cpp').read_text()
s=s.replace('int i,j; double w;', 'int i,j,cut; double w;')
s=s.replace(' vector<Cdf> cuts;', ' vector<Cdf> cuts;vector<vector<int>> at;int offset[Max][Max];')
s=s.replace('   dim=n;', '   dim=n;at.resize(n);')
s=s.replace('for(int s=Lo[j];s<=Hi[i];s+=stride)cuts.push_back({i,j,s}),dim++;','''for(int s=max(0,Lo[j]-1);s<=min(n-2,Hi[i]);s+=stride){
      at[s+1].push_back(dim);cuts.push_back({i,j,s});dim++;
    }''')
s=s.replace('   for(int t=1;t<n;t++)st.insert','   for(auto [i,j,s]:cuts)if(allowed[i][j])st.insert({i,j});\n   for(int t=1;t<n;t++)st.insert')
s=s.replace('pairs[t].push_back({i,j,0});','''pairs[t].push_back({i,j,0,0});
   for(int t=1;t<n;t++){
     for(int m:at[t]){auto [i,j,s]=cuts[m-n];offset[i][j]=m;}
     for(auto&e:pairs[t])e.cut=offset[e.i][e.j];
     for(int m:at[t]){auto [i,j,s]=cuts[m-n];offset[i][j]=0;}
   }''')
s=s.replace('(*p)[s][v]-=l;', '(*p)[s+1][v]-=l;')
s=s.replace('       for(int j:active[t])b0[j]=Best{};','''       for(int m:at[t]){auto [i,j,s]=cuts[m-n];w[i][j]+=price(y[m]*y[m]);}
       for(int j:active[t])b0[j]=Best{};''').replace('       for(int j:active[t])a[j]=b0[j];','''       for(int j:active[t])a[j]=b0[j];
       for(int m:at[t]){auto [i,j,s]=cuts[m-n];w[i][j]-=price(y[m]*y[m]);}''')
s=s.replace('max(-100.,', 'max(-460.,')
s=s.replace('       b[s][v]-=d;', '       b[s+1][v]-=d;')
s=s.replace('           for(const auto&e:pairs[t])a[e.j]+=f[e.i]*e.w;','''           for(auto&e:pairs[t]){
               if(e.cut)e.w=q[e.i][e.j]*exp(min(110.,y[e.cut]*y[e.cut]/tempo));
               a[e.j]+=f[e.i]*e.w;
            }''')
s=s.replace('       for(const auto&e:pairs[t])z[e.i]+=e.w*r[e.j];','''       for(const auto&e:pairs[t]){
           double u=e.w*r[e.j];z[e.i]+=u;
           if(e.cut)gr[e.cut]+=2*y[e.cut]*u*F[t-1][e.i];
       }''')
s=s.replace('gr[id]=2*y[id]*((s?Hstar[s-1][u]:0.)-Hstar[s][v]);','gr[id]+=2*y[id]*((s?Hstar[s-1][u]:0.)-Hstar[s+1][v]);')
s=s.replace('for(double t:{.065,.023,.009,.0035,.0015,.0006,.00025})','for(double t:{.043,.015,.006,.0025})')
s=s.replace('int it=argc>4?atoi(argv[4]):80;', 'int it=argc>4?atoi(argv[4]):80;')
s=s.replace('ensure(argc>=2,','ensure(argc>=2&&(argc<4||atoi(argv[3])>=1),')
s=s.replace('if(s)(*p)[s-1][u]+=l;','if(s)(*p)[s-1][u]+=l;')
s=s.replace('Lambda_s*(1[a<s] - 1[b<=s])','Lambda_s*(1[a<s] - 1[b<=s+1] + 1[a=s and b=s+1])')
Path('flatstrong.cpp').write_text(s)
