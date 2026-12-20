#!/usr/bin/env python3
"""Independent exact validation by enumerating every structurally legal small route.
For each violated strict certificate, explicitly execute its mapping and verify
original windows, precedence, budget, and both true score endpoint inequalities.
No known optimal route used; the proven strict domination avoids numerical log comparisons.
"""
import subprocess,itertools,random,sys,tempfile,json,csv
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'phase13'))
from benchmark import read_problem
KEYS='n original_pairs original_width base_pairs base_width final_pairs final_width incomparable structureL costL orderL structureR costR orderR structureS costS arcS arcOnly prepared sec'.split()
def certs(path):
    with open(path,'rb') as f:
        run=subprocess.run([str(ROOT/'bin/persist')],stdin=f,capture_output=True,text=True,check=True,timeout=4.3)
    ls=run.stdout.splitlines();ss=ls[0].split()
    if ss[0]=='skip':return dict(n=int(ss[1]),skip=True),[]
    assert ss[0]=='summary'
    data=dict(zip(KEYS,map(int,ss[1:-1])));data['sec']=float(ss[-1])
    cs=[]
    for line in ls[1:]:
        f=line.split();assert f[0]=='cert'
        u,v=int(f[1]),int(f[2]);c=f[3];D,z1,z2=map(int,f[4:])
        assert u!=v and c in ['L','R','S'] and D<=0 and z1>0 and z2>0
        cs.append((u,v,c,D,z1,z2))
    assert len(cs)==data['orderL']+data['orderR']+data['arcS']
    return data,cs
def valid(P,p,pos):
    return all(P.win[i][0]<=t<=P.win[i][1] for t,i in enumerate(p)) and all(pos[a]<pos[b] for a,b in P.edges)
def metrics(P,p):
    c=0;context=P.initial
    for i in p:c+=context*P.pin[i]+P.out[i]*P.pout[i];context+=P.out[i]
    return c,sum(P.gain[a][b] for a,b in zip(p,p[1:])),sum(P.risk[a][b] for a,b in zip(p,p[1:]))
def check(path,kind):
    P=read_problem(str(path));data,cs=certs(path);n=P.n;Q=sum(P.quality)
    hm=Q+(n-1)*max(P.gain[i][j] for i in range(n) for j in range(n) if i!=j)
    ct=dict(case=path.stem,kind=kind,n=n,certificates=len(cs),orders=sum(c[2]!='S' for c in cs),arcs=sum(c[2]=='S' for c in cs),
            feasible=0,structural=0,all_permutations=0,map_checks=0,checkL=0,checkR=0,checkS=0,skip=int(data.get('skip',False)))
    pos=[0]*n
    for p in itertools.permutations(range(n)):
        ct['all_permutations']+=1
        for t,i in enumerate(p):pos[i]=t
        if not valid(P,p,pos):continue
        ct['structural']+=1
        bill,G,R=metrics(P,p)
        if bill>P.budget:continue
        ct['feasible']+=1
        for u,v,c,D,z1,z2 in cs:
            a,b=pos[v],pos[u]
            if a>=b or (c=='S' and b!=a+1):continue
            p2=list(p)
            if c=='L':p2.remove(u);p2.insert(a,u)
            elif c=='R':p2.remove(v);p2.insert(b,v)
            else:p2[a],p2[b]=p2[b],p2[a]
            np=[0]*n
            for t,i in enumerate(p2):np[i]=t
            assert valid(P,p2,np),(path,c,u,v,p,p2)
            assert len(set(p2))==n and np[u]<np[v]
            C2,G2,R2=metrics(P,p2);dc=C2-bill
            assert C2<=P.budget and dc<=D<=0,(path,c,u,v,p,D,dc)
            for h,z in [(Q,z1),(hm,z2)]:
                val=P.budget*(500000*(G2-G)-h*(R2-R))-500000*h*dc
                assert val>=z>0,(path,c,u,v,p,val,z)
            ct['map_checks']+=1;ct['check'+c]+=1
    assert ct['feasible']>0,(path,P.budget)
    return ct
def make_synth(path,n,rng,case):
    p=list(range(n));rng.shuffle(p);pos={i:t for t,i in enumerate(p)}
    out=[rng.randrange(1,25)*100 for _ in p];fee=[rng.randrange(1,25)*100 for _ in p]
    # All arcs same or weakly varying: healthy positive-control for strict
    # certificates in the absence of adverse adjacency conflicts.
    g=[[rng.randrange(0,3) if case%3==2 else 10 for j in p]for i in p]
    r=[[rng.randrange(0,3) if case%3==2 else 1 for j in p]for i in p]
    wins=[(0,n-1)]*n
    if case%2:
        for i in p:
            if rng.random()<.5:wins[i]=(rng.randint(0,pos[i]),rng.randint(pos[i],n-1))
    edges=[(a,b) for a in p for b in p if pos[a]<pos[b] and case%3==1 and rng.random()<.12]
    cost=0;ctx=100
    for i in p:cost+=ctx*fee[i]+out[i]*100;ctx+=out[i]
    budget=cost*2
    lines=[f'{n} 100 {budget}']
    lines.extend(f'50.000 {out[i]} {fee[i]} 100' for i in p) # task row by numeric id below
    lines=[lines[0]]+[f'50.000 {out[i]} {fee[i]} 100' for i in range(n)]
    lines+=[' '.join(f'{x}.000' for x in row) for row in g]
    lines+=[' '.join(f'0.{x:03}' for x in row) for row in r]
    lines+=[str(len(edges))]+[f'{a+1} {b+1}'for a,b in edges]+[f'{a+1} {b+1}'for a,b in wins]
    path.write_text('\n'.join(lines)+'\n')
def main():
    rows=[]
    for path in sorted((ROOT.parent/'phase12/small_exact/inputs').glob('*.in')):
        rows.append(check(path,'historical'))
    rng=random.Random(20261227)
    with tempfile.TemporaryDirectory() as d:
        for k in range(48):
            n=3+k%5;p=Path(d)/f'P{k:02}.in';make_synth(p,n,rng,k);rows.append(check(p,'synthetic'))
    with (ROOT/'persist_small.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    totals={}
    for k in ['historical','synthetic']:
        ss=[r for r in rows if r['kind']==k];totals[k]={'instances':len(ss),**{x:sum(r[x] for r in ss) for x in rows[0] if x not in ['case','kind','n']}}
    totals['failures']=0;print(json.dumps(totals,indent=2))
if __name__=='__main__':main()
