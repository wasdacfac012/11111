"""Produce the two-ended variant from lazy.cpp."""
from pathlib import Path
root=Path(__file__).resolve().parent
s=(root/'lazy.cpp').read_text()
s=s.replace(' Seq path;',' Seq path,back;L db=0,zb=0,fb=0;\n int head()const{return back.empty()?n:back.back();}')
s=s.replace('bool slot=false;', '''bool slot=false,flipped=false;
 L tc[Max][Max];
 L get(int i,int j)const{return flipped?tc[i][j]:cost[i][j];}
 void turn(bool rev){
    if(rev==flipped)return;
    for(int&i:active)i=col[i];
    swap(col,row);swap(u,v);flipped=rev;
 }''')
s=s.replace('cost[i][j]=L(clamp(floor(c),0.,1.e12));','cost[i][j]=tc[j][i]=L(clamp(floor(c),0.,1.e12));')
s=s.replace('   IV rows,cols,both;', '   flipped=false;IV rows,cols,both;')
s=s.replace('slot?(j<n&&j>=level):(j==n||!p.set[j])','slot?(j<n-int(p.back.size())&&j>=level):((j<n&&!p.set[j])||j==p.head())')
s=s.replace('void fill(const Prefix&p,bool reset){','void fill(const Prefix&p,bool reset,bool rev){').replace('   x=slot?int(p.path.size()):p.tail();','''   turn(rev&&!slot);
   x=slot?(rev?n-1-int(p.back.size()):int(p.path.size())):(rev?p.head():p.tail());''')
s=s.replace('cost[r][j]-u[r]', 'get(r,j)-u[r]').replace('r.push_back(cost[a][col[b]])','r.push_back(get(a,col[b]))').replace('sum+=cost[i][col[i]];assert(cost[i][col[i]]==','sum+=get(i,col[i]);assert(get(i,col[i])==')
s=s.replace('struct Branch{Prefix p;', 'struct Branch{bool rev;Prefix p;')
a=s.index('shared_ptr<Branch> expand(');b=s.index('void search(',a)
s=s[:a]+'''long long turns[2]{};
vector<Move> side(const Prefix&p,bool rev){
 auto&m=model;int h=rev?p.head():p.tail(),t=rev?n-1-int(p.back.size()):int(p.path.size());
 Bits ready,due;
 for(int y=0;y<n;y++)if(!p.set[y]){
    if(Lo[y]<=t&&Hi[y]>=t&&((rev?succs[y]:preds[y])&~p.set).none())ready.set(y);
    if(rev?Lo[y]>=t:Hi[y]<=t)due.set(y);
 }
 if(due.count()>1)return {};
 if(due.any())ready&=due;
 if(ready.none())return {};
 arcQuote.fill(p,false,rev);slotsQuote.fill(p,false,rev);
 vector<Move>list;
 L d=rev?m.totalD-p.db:p.ds,z=rev?-m.totalY-p.zb:p.zs;
 double spare=0;
 if(rev&&p.path.size())spare=.5*slots.leaving[p.tail()][p.path.size()-1];
 if(!rev&&p.back.size())spare=.5*slots.entering[p.head()][n-p.back.size()];
 for(int y=ready._Find_first();y<n;y=ready._Find_next(y)){
    int i=rev?y:h,j=rev?h:y;
    if(m.floorQ[i][j]==INF)continue;
    L spent=p.spent+m.D[y]*((rev?-p.fb:p.flow+m.E[y])-m.mandatory[y]);
    for(int w=0;w<n;w++)if(!p.set[w])spent+=rev?m.inv[w][y]:m.inv[y][w];
    if(spent+m.minBill>capB*ScaleF)continue;
    L pay=d*(m.Y[i]+m.Y[j])+z*(m.D[i]+m.D[j]);
    double real=arc[i][j].risk*(m.H/500000.)-arc[i][j].gain+m.alpha*pay
                -m.u[i]-m.v[j]-slots.a[i]-slots.b[j]-slots.phi[y]-slots.clock[t];
    double raw=p.raw+real;
    double bound=raw+arcQuote.remain[y]+slotsQuote.remain[y]+spare+.5*(rev?slots.entering[y][t]:slots.leaving[y][t]);
#ifdef RESERVE
    // Positive part of the divergence of remaining money and uniform demand.
    double total=double(ScaleF*capB-m.minBill);
    double reserve=total*(n-1-int(p.path.size()+p.back.size()))/n;
    double balance=max(1.,total-spent);
    if(balance<reserve&&m.eta>1)
        bound+=(m.eta-1.)*m.H/(ScaleF*capB)*(balance-reserve+reserve*log(reserve/balance));
#endif
    list.push_back({bound,raw,spent,y});
 }
 sort(list.begin(),list.end(),[](auto a,auto b){return a.key>b.key;});
 return list;
}
shared_ptr<Branch> expand(Prefix p,bool reset){
 ++nodes;
 if(reset){arcQuote.recover(p);slotsQuote.recover(p);++restored;}else ++carried;
 auto f=side(p,false);if(f.empty())return {};
#ifdef FORWARD
 bool rev=false;vector<Move> r;
#else
 auto r=side(p,true);if(r.empty())return {};
 auto critical=[](const vector<Move>&w){
    return w.size()==1?1.e90:w[w.size()-2].key-w.back().key;
 };
 bool rev=critical(r)>critical(f);
 if(!rev){arcQuote.fill(p,false,false);slotsQuote.fill(p,false,false);}
#endif
 ++turns[rev];auto branch=make_shared<Branch>();branch->rev=rev;
 branch->list=move(rev?r:f);queued+=branch->list.size();
 branch->p=move(p);return branch;
}
''' +s[b:]
s=s.replace('p.path.push_back(y);p.set.set(y);','(q->rev?p.back:p.path).push_back(y);p.set.set(y);')
s=s.replace('p.ds+=model.D[y];p.zs+=model.E[y]-ScaleF*job[y].fee;p.flow+=model.E[y];','''(q->rev?p.db:p.ds)+=model.D[y];(q->rev?p.zb:p.zs)+=model.E[y]-ScaleF*job[y].fee;(q->rev?p.fb:p.flow)+=model.E[y];''')
s=s.replace('if(int(p.path.size())==n){','''if(int(p.path.size()+p.back.size())==n){
      p.path.insert(p.path.end(),p.back.rbegin(),p.back.rend());''')
s=s.replace('<<" score "<<best','<<" front "<<turns[0]<<" back "<<turns[1]<<" score "<<best')
(root/'duplex.cpp').write_text(s)
