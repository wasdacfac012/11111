# Return to the L10 search policy for each trial. Only the shared C++ kernels are reused.
def active(kind):
 rep('namespace routing{','#pragma GCC optimize("O3")\nnamespace routing{')
 if kind==0:
  # One pass per sweep. Don't revisit the same boundary while its successors are unchanged.
  rep('Tour root(ans),r;', '''Tour root(ans),r;
 int cooldown[Max]={},previous[Max];
 fill_n(previous,n+1,-1);
 Seq idle(n+1);
 iota(idle.begin(),idle.end(),0);
 int pickAt=0;
 auto take=[&](){
  if(!pickAt){
   pickAt=n+1;
   for(int i=n;i>0;i--)swap(idle[i],idle[rnd(i+1)]);
  }
  int i=idle[--pickAt];
  int l=root.at(i-1),q=root.at(i);
  if(previous[l]!=q)cooldown[l]=0;
  return i;
 };''')
  rep('r.cap=capB+capB/800;', '''if(tries%3){
  int best=-1;double high=-1e100;
  for(int t=0;t<6;t++){
   int i=t?take():cut,l=r.at(i-1),q=r.at(i);
   double score=loss(l,q)-.027*min(cooldown[l],8)/n;
   if(score>high)best=i,high=score;
  }
  if(best>=0)cut=best;
 }
 int firstL=r.at(cut-1),firstR=r.at(cut);
 r.cap=capB+capB/800;''')
  rep('if(win){stale=0;amount=max(6,amount-2);}', '''if(previous[firstL]!=firstR||win)cooldown[firstL]=0;
 previous[firstL]=firstR;
 if(!win&&!(local>prev))++cooldown[firstL];
 if(win){stale=0;amount=max(6,amount-2);}''')
 if kind==1:
  # Use the same directed split kernel when the slack test is cheap enough.
  rep('if(runway&&tries%9){', '''if((runway&&tries%9)||(freeRun&&!flat&&tries%5==0&&z<3)){''')
  rep('int reach=z?(z<3?5:4):8;', 'int reach=freeRun?(z?3:5):z?(z<3?5:4):8;')
  rep('if(abs(i-k)<2||seen[i])return;', 'if(abs(i-k)<2||seen[i])return;')
  rep('if(k){int m=z?7:14;', 'if(k){int m=freeRun?(z?5:10):(z?7:14);')
  rep('if(k<n){int m=z?7:14;', 'if(k<n){int m=freeRun?(z?5:10):(z?7:14);')
  rep('int h=z?4:7;', 'int h=freeRun&&tries%5==0?(z?2:4):(z?4:7);')
 if kind==2:
  # Keep separate direction-specific edge queues, scan farther only on stalls.
  rep('int count=min(18,int(ranks.size()));','int count=min(34,int(ranks.size()));')
  rep('int h=z?4:7;', 'int h=stale<47?(z?4:7):(z?3:5);')
  rep('if(A-l>=(z?10:15))break;','if(A-l>=(stale<47?(z?10:15):(z?14:23)))break;')
  rep('if(B-r>=(z?10:15))break;','if(B-r>=(stale<47?(z?10:15):(z?14:23)))break;')
  rep('int cnt=runway?(z?6:10):(z?10:14);\nfor(int u:outE', 'int cnt=(runway?(z?6:10):(z?10:14))+(stale>=47?(z?3:9):0);\nfor(int u:outE')
  rep('int cnt=runway?(z?6:10):(z?10:14);\nfor(int u:inE', 'int cnt=(runway?(z?6:10):(z?10:14))+(stale>=47?(z?3:9):0);\nfor(int u:inE')
  rep('int breadth=4+rnd(4);','int breadth=stale<47?4+rnd(4):3+rnd(3);')
  rep('int rank=min(rnd(wanted.size()),rnd(wanted.size()));', 'int top=min(18,int(wanted.size()));int rank=min(rnd(top),rnd(top));')
  rep('int v=adj[min(rnd(adj.size()),rnd(adj.size()))],j=r.pos[v];','int top=min(18,int(adj.size()));int v=adj[min(rnd(top),rnd(top))],j=r.pos[v];')
