from pathlib import Path
here=Path(__file__).resolve().parent
s=(here/'adapt.cpp').read_text().replace('etaScale=.25','etaScale=5.')
s=s.replace('x[z+d]-mean)*Scale','x[z+d]-mean)*(mu/(M*eta0))*Scale')
s=s.replace('double off=(1000.*eta*e.diff/capB-p[z]-p[z+1]-p[z+2]-p[z+3])/4;', 'double r=eta/eta0,off=(1000.*eta*e.diff/capB-r*(p[z]+p[z+1]+p[z+2]+p[z+3]))/4;')
s=s.replace('a[i][k]=p[z]+off;b[i][k]=p[z+1]+off;a[k][i]=-p[z+2]-off;b[k][i]=-p[z+3]-off;', 'a[i][k]=r*p[z]+off;b[i][k]=r*p[z+1]+off;a[k][i]=-r*p[z+2]-off;b[k][i]=-r*p[z+3]-off;')
s=s.replace('deta+=1000.*e.diff/capB*avg;', 'deta+=(a[i][k]*da[i][k]+b[i][k]*db[i][k]+a[k][i]*da[k][i]+b[k][i]*db[k][i])/eta;')
s=s.replace('  g[ea]=etaScale*deta;', '  for(int t=n+1;t<ea;t++)g[t]*=eta/eta0;g[ea]=etaScale*deta;')
s=s.replace('cerr<<"eta "<<mu','cerr<<"deriv "<<g[ea]/etaScale<<" eta "<<mu')
(here/'perspective.cpp').write_text(s)
