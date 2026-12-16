# Cache one exact utility per live state. Skip unused prefix data only inside the constant-cost beam.
exec(P('f2.py').read_text())
rep('Sol bestSol,cheap;', 'Sol bestSol,cheap;double bestUtility=-1e100;')
rep('bestSol=v;\nans=path;', 'bestSol=v;bestUtility=v.util();\nans=path;')
rep('Sol value;\ndouble nw12=0;', 'Sol value;double scoreCache=0;\ndouble nw12=0;')
rep('value(eval(seq)),cap(capB){','value(eval(seq)),scoreCache(value.util()),cap(capB){')
rep('void inherit(const Tour& src,Move m,Sol trial){','''void updateBest(){
 if((value.bill>capB||bestSol.bill>capB?value.bill<bestSol.bill:scoreCache>bestUtility+1e-13)||value.bill<cheap.bill)keep(seq);
}
void inherit(const Tour& src,Move m,Sol trial,double cached){''')
rep('memcpy(pref,src.pref,(a+1)*sizeof(*pref));','''if(flat){
 for(int i=a;i<d;i++)pos[x[i]]=i;
}else{
 memcpy(pref,src.pref,(a+1)*sizeof(*pref));''')
rep('rebuild(a,d);value=trial;cap=src.cap;nw12=src.nw12;','rebuild(a,d);}\n value=trial;scoreCache=cached;cap=src.cap;nw12=src.nw12;')
rep('rebuild(a,d);\nvalue=trial;', 'rebuild(a,d);\nvalue=trial;scoreCache=value.util();')
assert s.count('if(value.beats(bestSol)||value.bill<cheap.bill) keep(seq);')==2
s=s.replace('if(value.beats(bestSol)||value.bill<cheap.bill) keep(seq);','updateBest();')
rep('double score,tax;', 'double score,tax,cached;')
rep('if(tsol.util()>champion+1e-13)val=1e10;', 'double saved=tsol.util();if(saved>champion+1e-13)val=1e10;')
rep('if(exact.util()>champion+1e-13)val=1e10;', 'double saved=exact.util();if(saved>champion+1e-13)val=1e10;')
rep('j,u,v,val,pen};','j,u,v,val,pen,saved};')
rep('j,u,v,val,tax};','j,u,v,val,tax,saved};')
rep('row.inherit(z?layer[p.who].r:root,p.m,p.v);','row.inherit(z?layer[p.who].r:root,p.m,p.v,p.cached);')
rep('double score=p.v.util()-p.tax','double score=p.cached-p.tax')
rep('info[l][head].c,p.pref[i]-p.pref[k]','info[l][head].c,mode==0?Load{}:p.pref[i]-p.pref[k]')
area('void chase(', 'void search(',lambda x:x.replace('bestSol.util()', 'bestUtility').replace('.value.util()', '.scoreCache'))
