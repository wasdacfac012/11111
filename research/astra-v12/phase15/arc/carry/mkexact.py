from pathlib import Path
d=Path(__file__).resolve().parent
s=(d/'mixed.cpp').read_text().replace('L d[MaxK]','Z d[MaxK]').replace('L wt[Max][Max],o[Max],fee[Max];','Z wt[Max][Max],fee[Max];L o[Max];').replace('L scalarMax=0,reference=0;', 'Z scalarMax=0,reference=0;').replace('L solve(const Seq&anchor','Z solve(const Seq&anchor')
s=s.replace('fee[i]=reverse?job[i].tok:job[i].fee;', 'fee[i]=Z(H)*500000*(reverse?job[i].tok:job[i].fee);')
s=s.replace('signedRound(Z(capB)*(Z(500000)*g.gain-Z(H)*g.risk),Z(H)*500000)','Z(capB)*(Z(500000)*g.gain-Z(H)*g.risk)')
s=s.replace('vector<VL> priority(n,VL(n+1,-INF));','const Z invalid=-(Z(1)<<120);vector<vector<Z>> priority(n,vector<Z>(n+1,invalid));').replace('L drift=0;', 'Z drift=0;').replace('L lowrank=LLONG_MAX;', 'Z lowrank=-invalid;').replace('L val=priority','Z val=priority').replace('if(val==-INF)','if(val==invalid)')
s=s.replace('L bestval=LLONG_MIN;','Z bestval=invalid;').replace('L y=u.d[h]+wt','Z y=u.d[h]+wt').replace('L high=LLONG_MIN;','Z high=invalid;').replace('L opt=tail.d[b]', 'Z opt=tail.d[b]').replace('L sc=0,u=0;', 'Z sc=0;L u=0;').replace('L first=solve(', 'Z first=solve(')
s=s.replace('namespace carry{','''namespace carry{
string dec(routing::Z a){bool neg=a<0;if(neg)a=-a;string s;do{s=char('0'+a%10)+s;a/=10;}while(a);return neg?"-"+s:s;}''')
for v in ['first','second','reference','scalarMax']:s=s.replace('<<'+v+'<<','<<dec('+v+')<<')
s=s.replace('if(++cnt[a]>255)throw length_error("long lane");','if(++cnt[a]>255)return -1;')
(d/'exact.cpp').write_text(s)
s=(d/'check.py').read_text().replace('return (1 if z>=0 else -1)*((abs(z)+d//2)//d)','return z').replace(')-sum(p.out[a]*p.pin[b]',')-H*500000*sum(p.out[a]*p.pin[b]')
s=s.replace('   for rev in [0,1]:','   os.environ["PROD"]=str([3,7,14,31,64][i%5])\n   for rev in [0,1]:')
s=s.replace('    best=None;valid=0','''    best=None;valid=0
    cond=[]
    for t,y in enumerate(scan):
     for b in range(st['k']):
      selected=[x for x in scan[:t] if lanes[x]==b]
      if len(selected)>caps[t][b]:cond.append((selected[len(selected)-caps[t][b]-1],y))''')
s=s.replace('     if any(sum((lanes[x]==b and y.index(x)>y.index(scan[t]))for x in scan[:t])>caps[t][b] for t in range(p.n)for b in range(st[\'k\'])):continue','     if any((pos[a]<pos[b])==bool(rev)for a,b in cond):continue')
s=s.replace(' rows=[];dest=D/name;dest.mkdir(exist_ok=True)',' os.environ.pop("PROD",None);rows=[];dest=D/name;dest.mkdir(exist_ok=True)')
(d/'checkexact.py').write_text(s)
