"""Independent exact audit of immutable pair.cpp. Run at root, CPU4.
Every emitted price step is compared against the exact rational maximum over
ALL feasible task permutations. Sampled steps also reconstruct pair projections by
enumerating their interleavings rather than reusing the C++ DP recurrence.
"""
import pathlib,sys,subprocess,csv,json,random,itertools,decimal,time,hashlib,math,tempfile
ROOT=pathlib.Path(__file__).resolve().parents[2]
D=ROOT/'phase14/fast'
sys.path.insert(0,str(ROOT/'phase12'))
from small_exact import mk,encode
from benchmark import Problem
T=10**10
K=500000
D100=decimal.Decimal(100)
decimal.getcontext().prec=70
def instrument():
    src=(D/'pair.cpp').read_text()
    marker='L z=dual();if(it==0)first=z;'
    assert src.count(marker)==1
    src=src.replace(marker,marker+'''
    cerr<<"STEP "<<it<<" "<<z;
    if(it==0||it==1||it==17||it==199||it==399){
      for(int i=0;i<n;i++)cerr<<" "<<p[i];
      for(int i=0;i<n;i++)cerr<<" "<<q[i];
    }
    cerr<<'\\n';
    ''')
    marker='cover.build();k=cover.chains.size();if(k>32)return 3;'
    assert src.count(marker)==1
    src=src.replace(marker,marker+'''
    cerr<<"COVER";
    for(auto&a:cover.chains){cerr<<" "<<a.size();for(int i:a)cerr<<" "<<i;}
    cerr<<'\\n'<<"WINDOW";
    for(int i=0;i<n;i++)cerr<<" "<<Lo[i]<<" "<<Hi[i];
    cerr<<'\\n';
    ''')
    (D/'pair_check_diag.cpp').write_text(src)
    binary=ROOT/'phase14/bin/pair_check_diag'
    subprocess.run(['g++','-std=c++17','-O3',str(D/'pair_check_diag.cpp'),'-o',str(binary)],check=True)
    return binary
def chains_case(seed):
    rnd=random.Random(seed)
    n=2+seed%9
    count=min(n,1+seed%5)
    w=rnd.sample(range(n),n);pos={u:i for i,u in enumerate(w)}
    cs=[w[i::count]for i in range(count)]
    edges=list({(a,b)for c in cs for a,b in zip(c,c[1:])}|{(a,b)for a in w for b in w if pos[a]<pos[b]and rnd.random()<(.22 if seed%4==0 else .04)})
    q=[rnd.randrange(0,100001)for _ in w]
    o=[rnd.randrange(0,50001)for _ in w];pin=[rnd.randrange(1,10001)for _ in w]
    if seed%5==0:o=[4*p for p in pin]
    if seed%7==0:o=[0]*n
    pout=[rnd.randrange(1,10001)for _ in w]
    gain=[[rnd.randrange(0,100001)if a!=b else 0 for b in w]for a in w]
    risk=[[gain[a][b]//100 if seed%3==0 else rnd.randrange(1001)for b in w]for a in w]
    initial=rnd.randrange(1,200001)
    if seed%4==0:win=[(pos[u],pos[u])for u in range(n)]
    elif seed%4==1:win=[(max(0,pos[u]-1),min(n-1,pos[u]+1))for u in range(n)]
    elif seed%4==2:win=[(0,n-1)]*n
    else:win=[(rnd.randrange(pos[u]+1),rnd.randrange(pos[u],n))for u in range(n)]
    fixed=initial*sum(pin)+sum(a*b for a,b in zip(o,pout))
    wc=fixed+sum(o[a]*pin[b]for i,a in enumerate(w)for b in w[i+1:])
    B=wc+[0,1,10**12,10**5][seed%4]
    return Problem(n,initial,B,q,o,pin,pout,gain,risk,edges,win),w
def closure(p):
    pre=[0]*p.n
    for a,b in p.edges:pre[b]|=1<<a
    for k in range(p.n):
        for i in range(p.n):
            if pre[i]>>k&1:pre[i]|=pre[k]
    return pre
def all_feasible(p,w):
    n=p.n;Q=sum(p.quality);H=Q+sum(p.gain[a][b]for a,b in zip(w,w[1:]));B=p.budget
    fixed=p.initial*sum(p.pin)+sum(a*b for a,b in zip(p.out,p.pout))
    D=H*B
    mx=None;best=None;count=0
    # Independent exhaustive recursion: original direct-predecessor requirements and POSITION windows,
    # exact account along context, hard budget. Prune only infeasible prefixes.
    req=[0]*n
    for a,b in p.edges:req[b]|=1<<a
    def dfs(t,mask,last,C,G,R,O):
        nonlocal count,mx,best
        if C>B:return
        if t==n:
            count+=1
            num=T*G*B-(T//K)*R*D-T*C*H
            if mx is None or num>mx:mx=num
            den=Q+100000*(n-1)
            val=(D100*(decimal.Decimal(Q+G)/den if den else 1)*(-decimal.Decimal(C)/B-decimal.Decimal(R)/K).exp())
            if best is None or val>best:best=val
            return
        for u in range(n):
            if mask>>u&1 or req[u]&~mask or not p.win[u][0]<=t<=p.win[u][1]:continue
            dfs(t+1,mask|1<<u,u,C+O*p.pin[u],G+(p.gain[last][u]if t else 0),R+(p.risk[last][u]if t else 0),O+p.out[u])
    dfs(0,0,-1,fixed,0,0,0)
    assert mx is not None and count
    return H,D,mx,best,count
def parse_cover(tokens):
    cs=[];i=0
    while i<len(tokens):
        z=tokens[i];cs.append(tokens[i+1:i+1+z]);i+=z+1
    return cs
def ref_create(p,cs,win,H):
    n=p.n;pre=closure(p);B=p.budget
    def hard(i,j):return bool(pre[j]>>i&1 or win[i][1]<=win[j][0])
    def wt(i,j):
        if i==j or pre[i]>>j&1 or any(pre[z]>>i&1 and pre[j]>>z&1 for z in range(n)) or max(win[i][0]+1,win[j][0])>min(win[i][1]+1,win[j][1]):return None
        return (T*p.gain[i][j]+H-1)//H-(T//K)*p.risk[i][j]
    weights=[[wt(i,j)for j in range(n)]for i in range(n)]
    def charge(c):return T*min(c,B)//B
    inside=p.initial*sum(p.pin)+sum(a*b for a,b in zip(p.out,p.pout))
    inside+=sum(p.out[a]*p.pin[b]for c in cs for i,a in enumerate(c)for b in c[i+1:])
    same=[(a,b)for c in cs for a,b in zip(c,c[1:])]
    pairs=[]
    for ia,a in enumerate(cs):
        for b in cs[ia+1:]:
            arr=[];length=len(a)+len(b)
            for ii in itertools.combinations(range(length),len(a)):
                isA=set(ii);ai=bi=0;order=[];bill=0;oa=ob=0;arc=[]
                for k in range(length):
                    if k in isA:u=a[ai];ai+=1;bill+=charge(ob*p.pin[u]);oa+=p.out[u]
                    else:u=b[bi];bi+=1;bill+=charge(oa*p.pin[u]);ob+=p.out[u]
                    if k and ((k-1 in isA)!=(k in isA)):arc.append((order[-1],u))
                    order.append(u)
                pos={u:i for i,u in enumerate(order)}
                if any(hard(v,u)for k,u in enumerate(order)for v in order[k+1:] if (u in a)!=(v in a)):continue
                if any(win[u][0]>i+n-length or win[u][1]<i for i,u in enumerate(order)):continue
                arr.append((bill,arc))
            assert arr
            pairs.append(arr)
    def recompute(P,Q):
        def red(i,j):
            w=weights[i][j]
            return 0 if w is None else max(0,w-P[i]-Q[j])
        z=sum(P)+sum(Q)-min(Q[i]for i in range(n)if win[i][0]==0)-min(P[i]for i in range(n)if win[i][1]==n-1)-charge(inside)
        z+=sum(red(i,j)for i,j in same)
        z+=sum(max(sum(red(i,j)for i,j in a)-b for b,a in r)for r in pairs)
        return z
    return recompute
def run_one(case,p,w,binary,tmp):
    H,den,mx,best,count=all_feasible(p,w)
    f=tmp/'p.in';a=tmp/'w.out';f.write_bytes(encode(p));a.write_text(' '.join(str(u+1)for u in w)+'\n')
    start=time.monotonic()
    with f.open('rb')as inp:r=subprocess.run([str(binary),str(a),'400','30'],stdin=inp,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=35)
    if H<10000:
        assert r.returncode==3,(case,H,r.returncode,r.stderr)
        return dict(case=case,n=p.n,valid=count,skip='H<10000',passes=0)
    assert r.returncode==0,(case,r.returncode,r.stderr[-300:])
    steps=[];samples=[];ref=None;cs=None
    for line in r.stderr.decode().splitlines():
        if line.startswith('COVER'):cs=parse_cover(list(map(int,line.split()[1:])));assert sorted(sum(cs,[]))==list(range(p.n))
        elif line.startswith('WINDOW'):
            d=list(map(int,line.split()[1:]));win=list(zip(d[::2],d[1::2]))
            ref=ref_create(p,cs,win,H)
        elif line.startswith('STEP'):
            it,z,*pq=map(int,line.split()[1:]);assert it==len(steps)
            assert z*den>=mx,(case,it,z,mx,den)
            steps.append(z)
            if pq:
                gr=ref(pq[:p.n],pq[p.n:]);assert gr==z,(case,it,gr,z)
                samples.append(it)
        elif line.startswith('{'):row=json.loads(line,parse_float=decimal.Decimal)
    assert row['passes']==len(steps)==400 and row['H']==H
    assert row['first']==steps[0] and row['dual']==min(steps)
    assert row['ap_only']*den>=mx
    assert row['pair_upper']>=best and row['ap_upper']>=best and row['best_upper']>=best,(case,row,best)
    assert row['width']==len(cs)
    return dict(case=case,n=p.n,width=row['width'],valid=count,passes=len(steps),projection_checks=len(samples),
      exact_score=str(best),ap_upper=str(row['ap_upper']),pair_upper=str(row['pair_upper']),best_upper=str(row['best_upper']),
      first=row['first'],dual=row['dual'],ap_only=row['ap_only'],tangent_floor=mx//den,tangent_ceiling=-(-mx//den),
      exact_gap=str(row['best_upper']-best),sec=float(row['sec']),wall=time.monotonic()-start)
def main():
    binary=instrument()
    cases=[('MK'+str(i),*mk(2026150+i))for i in range(84)]
    cases += [('CHAIN'+str(i),*chains_case(260300+i))for i in range(72)]
    cases += [('ONE',Problem(1,10000,100000,[33333],[4],[2],[4],[[0]],[[0]],[],[(0,0)]),[0]),
        ('LOW_H',Problem(1,10000,100000,[9999],[4],[2],[4],[[0]],[[0]],[],[(0,0)]),[0])]
    rows=[]
    with tempfile.TemporaryDirectory()as td:
        for i,(case,p,w) in enumerate(cases):
            try:rows.append(run_one(case,p,w,binary,pathlib.Path(td)))
            except Exception as e:
                rows.append(dict(case=case,n=p.n,error=repr(e)))
                print('ERROR',case,e,flush=True)
            if(i+1)%20==0:print(i+1,flush=True)
    with (D/'pair_check.csv').open('w')as f:
        wr=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));wr.writeheader();wr.writerows(rows)
    ok=[r for r in rows if 'error'not in r and 'skip'not in r]
    result=dict(total=len(rows),success=len(ok),skip=sum('skip'in r for r in rows),error=sum('error'in r for r in rows),feasible_routes=sum(r['valid']for r in ok),
        checked_price_steps=sum(r['passes']for r in ok),exact_projection_checks=sum(r['projection_checks']for r in ok),mean_pair_gap=float(sum(decimal.Decimal(r['pair_upper'])-decimal.Decimal(r['exact_score'])for r in ok)/len(ok)),
        mean_ap_gap=float(sum(decimal.Decimal(r['ap_upper'])-decimal.Decimal(r['exact_score'])for r in ok)/len(ok)),
        best_pair_stronger=sum(decimal.Decimal(r['pair_upper'])<decimal.Decimal(r['ap_upper'])for r in ok),source_sha=hashlib.sha256((D/'pair.cpp').read_bytes()).hexdigest())
    print('RESULT',json.dumps(result),flush=True)
    (D/'pair_check_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    assert result['error']==0
if __name__=='__main__':main()
