from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'lift.cpp').read_text().replace('int H,dim;','''int H,dim,oldH,ea;
L C0;
double eta0,etaScale=.25,kScale=.05;
''').replace('struct Pair{int i,k;L inv;};','struct Pair{int i,k;L inv;L diff;};')
s=s.replace('base=(T/M)*(mu-M)','C0=smith;base=(T/M)*(mu-M)').replace('a<=b?j:i,c});','a<=b?j:i,c,abs(a-b)});')
s=s.replace('dim=n+1+4*pairs.size();','ea=n+1+4*pairs.size();dim=ea+2;oldH=H;eta0=double(mu)/M;')
s=s.replace('L c=base;','''mu=llround(clamp(eta0+x[ea]*etaScale,1.,100.)*M);
  H=min<L>(Q+100000LL*(n-1),llround(oldH/clamp(1.+x[ea+1]*kScale,.5,1.5)));
  base=(T/M)*(mu-M)-downward(Z(T/M)*mu*C0,capB);
  for(auto&pr:pairs)pr.inv=downward(Z(T/M)*mu*pr.diff,capB);
  L c=base;''')
s=s.replace('L w=weight[i][j]-B[j][i];','L w=upward(Z(T)*arc[i][j].gain,H)-20000LL*arc[i][j].risk-B[j][i];')
s=s.replace('  double val=0;g.assign(dim,0);','''  const double k=1.+kScale*p[ea+1],eta=eta0+p[ea]*etaScale;
  g.assign(dim,0);
  if(k<.5||k>1.5||eta<1.||eta>100.)return 1.e100;
  double val=1000.*(k*double(Q)/oldH-log(k)+eta*(1.-double(C0)/capB));
  double deta=1000.*(1.-double(C0)/capB),dk=1000.*(double(Q)/oldH-1./k);''')
s=s.replace('double off=(e.inv/Scale-p[z]', 'double off=(1000.*eta*e.diff/capB-p[z]')
s=s.replace('double h=e.w+p[j]-b[j][i];','double h=e.w+(k-1.)*(1000.*arc[i][j].gain/oldH)+p[j]-b[j][i];')
s=s.replace('g[j]+=r;db[j][i]-=r;', 'dk+=r*1000.*arc[i][j].gain/oldH;g[j]+=r;db[j][i]-=r;')
s=s.replace('    g[z++]=da[i][k]-avg;', '    deta+=1000.*e.diff/capB*avg;g[z++]=da[i][k]-avg;')
s=s.replace('  return val;\n}', '  g[ea]=etaScale*deta;g[ea+1]=kScale*dk;return val;\n}')
s=s.replace('VD bestx=x;', 'VD bestx=x;L upper=exact::ub(H,best);')
s=s.replace('if(l<best){best=l;bestx=x;}cerr<<tau', 'if(exact::ub(H,l)<upper){best=l;bestx=x;upper=exact::ub(H,l);}cerr<<"eta "<<mu<<" H "<<H<<" "<<tau')
s=s.replace('L best=fit(iters,end);assert(best>=threshold);', '''L best=fit(iters,end);
 threshold=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 assert(best>=threshold);''')
s=s.replace('if(dim>175000)','if(dim>520000)')
(here/'adapt.cpp').write_text(s)
