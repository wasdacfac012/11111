# Save dispersed alternative paths and merge their best pieces on plateaus.
exec(P('f2.py').read_text())
rep('Tour root(ans),r;', '''Tour root(ans),r;
Seq reservePath[5];
int cursor=0;
double reserveValue[5];
fill_n(reserveValue,5,-1e99);''')
rep('if(!freeRun&&tries%87==0)combine(ans,beam?root.seq:r.seq,rnd(2),stop);','''if(!freeRun&&tries%87==0)combine(ans,beam?root.seq:r.seq,rnd(2),stop);
if(stale>12&&!branch.empty()&&tries%11==0&&branch!=ans){
 auto t=eval(branch);
 double value=t.util();
 if(t.bill<=capB&&value>bestScore-.64/n){
  int id=cursor%5;
  for(int i=0;i<5;i++){
   if(reservePath[i].empty())continue;
   int different=0;
   for(int k=0;k<n;k++)if(branch[k]!=reservePath[i][k]&&++different>n/12)break;
   if(different<=n/12){id=i;break;}
  }
  if(value>reserveValue[id]||tries%55==0){
   reserveValue[id]=value;
   reservePath[id]=branch;
   cursor++;
  }
 }
}
if(stale&&stale%90==0&&sec()<stop){
 int id=rnd(5);
 if(!reservePath[id].empty()&&reservePath[id]!=ans){
  combine(ans,reservePath[id],rnd(2),min(stop,sec()+.008));
  if(!freeRun&&root.seq!=ans)combine(root.seq,reservePath[id],rnd(2),min(stop,sec()+.005));
 }
}''')
