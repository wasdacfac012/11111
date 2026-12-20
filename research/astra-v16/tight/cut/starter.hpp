// Complete a route by the minimum extra certified exposure within the first
// tight deadline. Any delivered sequence still requires complete validation.
Seq cheapOrder(const Model&m,bool reverseDirection){
 Bits used;
 L invLeft[Max]{},flow=0,spent=0;
 int lo[Max],hi[Max],due[Max]{};
 for(int i=0;i<n;i++){
    lo[i]=reverseDirection?n-1-Hi[i]:Lo[i];hi[i]=reverseDirection?n-1-Lo[i]:Hi[i];
    ++due[hi[i]];
    for(int j=0;j<n;j++)invLeft[i]+=reverseDirection?m.inv[j][i]:m.inv[i][j];
 }
 Seq p;
 for(int t=0;t<n;t++){
    int slack=0,r=t;
    for(;r<n;r++)if((slack+=1-due[r])<=0)break;
    if(slack<0)return {};
    L best=INF;int chosen=-1;
    for(int i=0;i<n;i++){
       if(used[i]||lo[i]>t||hi[i]<t||hi[i]>r)continue;
       if(((reverseDirection?succs[i]:preds[i])&~used).any())continue;
       L delta=invLeft[i]+m.D[i]*((reverseDirection?flow:flow+m.E[i])-m.mandatory[i]);
       assert(delta>=0);
       if(delta<best||(delta==best&&hi[i]<hi[chosen]))best=delta,chosen=i;
    }
    if(chosen<0||m.minBill+spent+best>capB*ScaleF)return {};
    p.push_back(chosen);used.set(chosen);--due[hi[chosen]];
    flow+=reverseDirection?-m.E[chosen]:m.E[chosen];spent+=best;
    for(int i=0;i<n;i++)invLeft[i]-=reverseDirection?m.inv[chosen][i]:m.inv[i][chosen];
 }
 if(reverseDirection)reverse(p.begin(),p.end());
 auto s=eval(p);assert(s.bill<=capB&&s.bill*ScaleF==m.minBill+spent);
 return p;
}
