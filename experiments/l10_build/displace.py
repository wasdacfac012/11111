# A directed chain of relocations with exact local evaluation; switch to displacing the item at the target slot in the paired variant.
def displace(pair):
 exec(P('f2.py').read_text(),globals())
 text='''void displace(double endAt){
 if(n<5)return;
 int tick=0,used[Max]={},d=5;
 while(sec()<endAt){
  Tour r(ans);
  ++tick;
  r.cap=capB+capB/1200;r.nw12=4;
  int u=r.seq[rnd(n)];
  double best=-1e30;
  for(int t=0;t<8;t++){
   int i=rnd(n-1);
   auto e=arc[r.seq[i]][r.seq[i+1]];
   double v=e.risk*rho-e.gain*(1./max(1,Q+bestSol.arcs.gain));
   if(v>best)best=v,u=r.seq[i+rnd(2)];
  }
  double startScore=bestSol.util();
  for(int z=0;z<d&&sec()<endAt;z++){
   int i=r.pos[u],take=-1;used[u]=tick;
   Move m{};Sol s;
   double high=-(z?.37:.48)/n,h=.025/n;
   for(int j=Lo[u];j<=Hi[u];j++){
    if(j==i||used[r.seq[j]]==tick)continue;
    Move q=%%%MOVE%%%;
    Sol v;
    double y=r.test(q,high-h,v);
    if(y<=high-h)continue;
    y+=roll()*h;
    if(y>high)high=y,m=q,s=v,take=r.seq[j];
   }
   if(take<0)break;
   r.apply(m,s);u=take;
   if(bestSol.util()>startScore+1e-12)break;
  }
  if(bestSol.util()>startScore+1e-12)d=5;
  else if(tick%27==0)d=min(20,d+2);
 }
}
'''
 text=text.replace('%%%MOVE%%%','Move{min(i,j),min(i,j)+1,max(i,j),max(i,j)+1}'if pair else 'i<j?Move{i,i+1,i+1,j+1}:Move{j,i,i,i+1}')
 rep('void search(){',text+'void search(){')
 rep('if(!doneDP&&!settled()&&bestSol.bill<=capB)chase(limit-.016,.089);','''if(!doneDP&&!settled()&&bestSol.bill<=capB){
 double e=limit-.016;
 chase(e-.35,.089);
 displace(e);
}''')
