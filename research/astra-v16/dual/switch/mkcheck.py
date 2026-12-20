from pathlib import Path
s=Path('check.cpp').read_text().replace('switch.cpp','pair.cpp').replace('make_unique<DP>','make_unique<PairDP>')
s=s.replace('int k=v.k;','''int k=v.k;
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)v.R[i][j]=double(int(rng()%20001)-10000);
   v.setupPair();''')
s=s.replace('worstR=0;','worstR=0,worstQ=0;')
s=s.replace('bills(1<<k);','bills(1<<k),pairs(1<<k);')
s=s.replace('ranks[m][s[i]]=i;','''ranks[m][s[i]]=i;
       for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(ranks[m][p[i]]<ranks[m][p[j]])pairs[m]+=v.R[i][j];''')
s=s.replace('b0=0,tot=0;','b0=0,tot=0,q0=0;')
s=s.replace('b0+=w*bills[m];','b0+=w*bills[m];q0+=w*pairs[m];')
s=s.replace('worstB=max(worstB,abs(b0','worstQ=max(worstQ,abs(q0/tot-v.expectedPair()));\n      worstB=max(worstB,abs(b0')
s=s.replace('double ee=0,bb=0;','double ee=0,bb=0,qq=0;')
s=s.replace('bb+=weights[m]*bills[m];','bb+=weights[m]*bills[m];qq+=weights[m]*pairs[m];')
s=s.replace('worstB=max(worstB,abs(bb','worstQ=max(worstQ,abs(qq/(tot*s)-v.expectedPair()-h*v.pairCoef(t)));\n         worstB=max(worstB,abs(bb')
s=s.replace('assert(worstB<','assert(worstQ<1.e-5&&worstB<')
s=s.replace('<<worstR<<','<<worstR<<" max_delta_pair "<<worstQ<<')
Path('check_pair.cpp').write_text(s)
