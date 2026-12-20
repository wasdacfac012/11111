from pathlib import Path
s=Path('relay.cpp').read_text()
s=s.replace('namespace packet{','namespace packet{\nint mu=1; I intbest[Max][Max];\n')
s=s.replace('500000*V(H);','500000*V(H)*mu;')
s=s.replace('if(delta>bestDelta)bestDelta=delta;', 'intbest[a][p]=max(intbest[a][p],I(delta));if(delta>bestDelta)bestDelta=delta;')
s=s.replace('for(bool b:{false,true}){','''for(mu=1;mu<=128;mu*=2){
  bestDelta=0;
  for(auto&r:intbest)fill_n(r,n+1,I(0));
  for(bool b:{false,true}){''')
s=s.replace('intbest[a][p]=max(intbest[a][p],I(delta));','''int x=rev?n-p:a,y=rev?n-a:p;
         intbest[x][y]=max(intbest[x][y],I(delta));''')
s=s.replace(' for(int i=0;i<n;i++)cout',''' I vals[Max]={};
 for(int i=0;i<n;i++){
   if(i)vals[i+1]=max(vals[i+1],vals[i]);
   for(int j=i+1;j<=n;j++)vals[j]=max(vals[j],(i?vals[i-1]:0)+intbest[i][j]);
 }
 cerr<<"mu "<<mu<<" complete "<<(!interrupted)<<" maxsingle "<<showI(bestDelta)<<" maxmulti "<<showI(vals[n])<<" L1bound "<<showI(bestDelta+I(500000)*H*(mu-1)*(capB-seed.bill))<<" LMbound "<<showI(vals[n]+I(500000)*H*(mu-1)*(capB-seed.bill))<<" t "<<sec()<<'\\n';
 if(interrupted)break;
 }
 for(int i=0;i<n;i++)cout''')
s=s.replace('if(delta>0&&seed.bill+df<=capB)','if(false&&delta>0&&seed.bill+df<=capB)')
Path('relay_price.cpp').write_text(s)
