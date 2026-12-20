#!/usr/bin/env python3
"""Recreate the six synthetic Astra V11 evaluation sets using Python and NumPy 2.3.5.
Run python3 Astra_V11_samples.py I --dest I or replace both I arguments with J.
The 75 inputs in each group form three 25-case suites. The generated
witnesses are for data validation. The timed solvers receive inputs only.

No reference arrays, answers, rankings or external programs are used.
The witness is sampled before edges, windows and reward/risk matrices.
"""
import argparse
import csv
import hashlib
import io
import os
from pathlib import Path
for env in ('OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[env]='1'
import numpy as np
SEEDS={'I': 'b4ae1681488e1c052de85fa958cba2a10cb26d9d8f5e01be542cf803dc394e1d', 'J': '15a5f785d33fe7a0837827eeaa28a0281482cb482457b89196a9832b689c6a29'}
MANIFEST={'I': 'f20bdc38e88a48a3c64330231b20735f8400c578103d689dd7485371f3499383', 'J': 'dc57aa84737a86d7697b35b02969de0230cea8ed554f452ed5ebec2c20d77a9c'}
DESIGN='group,template,nmid,shape,degree,partial,radius,noise,headroom,reward\nV1,01,440,open,0,0,0,.220,1.66,spike\nV1,02,455,flat,.48,1,.230,.00,.83,shelf\nV1,03,485,chain,1.13,1,.334,.117,.69,paired\nV1,04,440,band,1.83,1,.042,.266,.88,skew\nV1,05,330,tight,.76,1,.130,.008,.0022,row\nV1,06,488,chain,1.11,1,.330,.131,1.02,paired\nV1,07,480,flat,.49,1,.228,.00,.26,shelf\nV1,08,315,open,0,0,0,.205,.71,spike\nV1,09,252,band,1.89,1,.042,.262,.47,skew\nV1,10,415,flat,.47,1,.219,.00,.30,shelf\nV1,11,195,open,0,0,0,.220,.86,spike\nV1,12,330,tight,.75,1,.131,.010,.0025,row\nV1,13,440,chain,1.12,1,.338,.103,.18,paired\nV1,14,415,open,0,0,0,.250,1.32,spike\nV1,15,440,flat,.49,1,.217,.0,.80,shelf\nV1,16,245,band,1.84,1,.046,.265,.82,skew\nV1,17,450,chain,1.11,1,.340,.117,.52,paired\nV1,18,355,tight,.76,1,.132,.007,.0020,row\nV1,19,220,flat,.47,1,.220,.00,.44,shelf\nV1,20,15,tiny,1.83,1,.725,.016,.075,skew\nV1,21,325,open,0,0,0,.194,.78,spike\nV1,22,415,tight,.77,1,.128,.007,.0021,row\nV1,23,420,chain,1.12,1,.329,.133,.61,paired\nV1,24,104,open,0,0,0,.190,.78,spike\nV1,25,315,band,1.86,1,.069,.273,.48,skew\nV2,01,280,broad,0,.185,0,.417,.61,range\nV2,02,355,broad,0,.181,0,.303,.47,range\nV2,03,435,focus,0,.716,.102,.117,.16,range\nV2,04,305,partial,0,.465,0,.015,.025,range\nV2,05,395,local,4.1,.715,.178,.004,.023,range\nV2,06,452,broad,0,.187,0,.272,.42,ribbon\nV2,07,72,focus,0,.716,.100,.106,.11,range\nV2,08,275,local,2.0,.708,.075,.006,.17,lowrisk\nV2,09,352,focus,0,.710,.120,.020,.05,capped\nV2,10,448,broad,0,.178,0,.415,.62,decoy\nV2,11,198,broad,0,.177,0,.362,.61,range\nV2,12,385,local,9.8,.451,0,.002,.010,range\nV2,13,452,broad,0,.180,0,.332,.56,trade\nV2,14,310,broad,0,.183,0,.340,.61,range\nV2,15,425,broad,0,.181,0,.305,.47,range\nV2,16,156,focus,0,.707,.121,.027,.155,range\nV2,17,372,partial,0,.458,.087,.009,.016,range\nV2,18,435,local,4.1,.710,.118,.004,.020,range\nV2,19,275,broad,0,.182,0,.265,.52,ribbon\nV2,20,28,focus,0,.718,.078,.009,.026,range\nV2,21,293,local,2.1,.710,.075,.003,.215,lowrisk\nV2,22,387,focus,0,.707,.127,.021,.061,capped\nV2,23,428,broad,0,.186,0,.367,.55,decoy\nV2,24,74,broad,0,.168,0,.479,.69,range\nV2,25,415,local,9.9,.462,0,.003,.009,range\nV3,01,420,open,0,0,0,.211,.70,range\nV3,02,438,flat,.54,1,.258,.0,.53,paired\nV3,03,462,chain,1.15,1,.372,.116,.51,skew\nV3,04,400,band,1.63,1,.041,.227,.66,paired\nV3,05,371,local,3.7,.688,.033,.011,.023,trade\nV3,06,451,broad,0,.241,0,.221,.45,ribbon\nV3,07,89,focus,0,.661,.145,.102,.13,capped\nV3,08,307,local,2.3,.652,.081,.026,.14,lowrisk\nV3,09,285,band,2.04,1,.048,.260,.44,row\nV3,10,443,broad,0,.165,0,.307,.58,decoy\nV3,11,188,open,0,0,0,.217,1.09,spike\nV3,12,380,local,8.9,.511,0,.006,.012,range\nV3,13,428,chain,1.13,1,.284,.148,.29,trade\nV3,14,342,broad,0,.243,0,.279,.49,range\nV3,15,446,flat,.43,1,.197,.0,.23,spike\nV3,16,224,band,1.72,1,.049,.302,.88,skew\nV3,17,397,partial,0,.376,.06,.020,.025,lowrisk\nV3,18,347,tight,.69,1,.143,.012,.003,range\nV3,19,296,broad,0,.209,0,.268,.52,ribbon\nV3,20,16,tiny,1.95,1,.608,.017,.044,range\nV3,21,279,local,1.95,.725,.092,.025,.18,paired\nV3,22,399,tight,.8,1,.115,.006,.0018,row\nV3,23,436,broad,0,.210,0,.271,.43,decoy\nV3,24,110,open,0,0,0,.170,.53,spike\nV3,25,418,local,10.25,.530,0,.006,.009,range\n'
REFERENCE_SIZES={13,25,70,100,150,200,225,250,270,275,290,300,315,320,345,350,370,390,410,420,425,435,440,445,450,500}
PROJECT={'open','flat','chain','band','tight','tiny'}
MIRROR={'focus','local','partial','broad'}
GROUPS=['V1','V2','V3']

def digest(data):
    return hashlib.sha256(data).hexdigest()

def rng(key,name):
    raw=hashlib.sha256(key+b'::'+name.encode('ascii')).digest()
    return np.random.Generator(np.random.PCG64(int.from_bytes(raw,'big')))

def recipes():
    with io.StringIO(DESIGN) as f:
        a=list(csv.DictReader(f))
    assert len(a)==75
    for group in GROUPS:
        assert sorted(int(v['template'])for v in a if v['group']==group)==list(range(1,26))
    return a

def support():
    # A fixed randomized partition of the size domain. The three group RNG
    # streams never consult each other's past draws. Within a group, draw
    # sizes without replacement. No input is isomorphic to any reference.
    banks={g:[] for g in GROUPS}
    for first in range(12,500,3):
        batch=list(range(first,first+3))
        rng(b'V/support/v1',str(first)).shuffle(batch)
        for g,n in zip(GROUPS,batch):
            if n not in REFERENCE_SIZES and n<500:banks[g].append(n)
    return banks

def schedule(key):
    a=recipes()
    bank=support()
    for group in GROUPS:
        v=[row for row in a if row['group']==group]
        rng(key,group+'-shuffle').shuffle(v)
        for slot,r in enumerate(v,1):
            serial=GROUPS.index(group)*25+slot
            case=f'V{serial:03}'
            center=int(r['nmid'])
            if r['shape']=='tiny':low,high=12,18
            elif center<40:low,high=21,35
            else:
                low=max(40,round(.876*center));high=min(499,round(1.124*center))
            eligible=[n for n in bank[group] if low<=n<=high]
            assert eligible,(group,center)
            z=rng(key,case+'-size')
            weights=np.array([max(1,round(.148*center+1-abs(n-center))) for n in eligible],dtype=np.int64)
            n=eligible[int(np.searchsorted(weights.cumsum(),z.integers(weights.sum()),side='right'))]
            bank[group].remove(n)
            yield case,slot,n,r

def associate(x,y,k):
    """CDF of independent U[0,1]+a*U[0,1], leaving the marginal uniform."""
    if not k:return x
    if k<0:y=1-y;k=-k
    z=x+k*y
    return np.where(z<k,z*z/(2*k),np.where(z>1,1-(1+k-z)**2/(2*k),z-.5*k))

def jobs(n,d,z):
    style=d['shape'];assert style in PROJECT|MIRROR
    project=style in PROJECT
    alt=d['group']=='V3'
    initial=int(z.integers(6000 if project else 1,199900))
    data=z.random((4,n))
    a,b,c,e=data
    if alt:
        c=associate(c,b,z.uniform(-.25,.25))
        e=associate(e,c,z.uniform(-.27,.27))
        a=associate(a,b,z.uniform(-.20,.20))
    if project:
        q=np.floor(14900+84400*a)
        fee=np.floor(399+9400*c)
        out=np.floor(390+9420*e)
        tok=np.floor(1550+37700*b)
        if style=='chain':
            tok[z.random(n)<z.uniform(.045,.086)]=0
        if style=='tight':
            fee=np.floor(4+9800*c**z.uniform(1.87,2.12))
        if style=='flat':
            mult,scale=[(7,2),(18,5),(19,5),(21,5),(9,2),(23,6)][int(z.integers(6))]
            base=np.floor(fee/scale)
            tok,fee=mult*base,scale*base
    else:
        q=np.floor(100001*a)
        tok=np.floor(50001*b)
        fee=np.floor(1+10000*c)
        out=np.floor(1+10000*e)
    if d['reward']=='decoy':
        q=np.floor(a*z.integers(855,1240))
    return initial,np.column_stack([q,tok,fee,out]).astype(np.int64)

def latent(d,j,z):
    n=len(j)
    if d['shape']=='flat':return z.permutation(n)
    t,p=j[:,1],j[:,2]
    # At these bounds, distinct ratios differ by >=1e-8 and binary64
    # resolves their order. Ties receive independent continuous keys.
    idx=np.lexsort((z.random(n),t/p))
    spread=float(d['noise'])*z.uniform(.86,1.16)
    offset=z.normal(0,spread*n,n)
    return idx[np.argsort(np.arange(n)+offset,kind='stable')]

def windows(order,d,z):
    n=len(order);shape=d['shape']
    lo=np.zeros(n,dtype=np.int64);hi=np.full(n,n-1,dtype=np.int64)
    if shape=='open':return lo,hi
    jitter=.13 if d['group']=='V3' else .066
    f=float(d['partial'])
    half=float(d['radius'])*z.uniform(1-jitter,1+jitter)
    if shape in PROJECT:
        # Two independent side extensions clipped to the horizon.
        coeff=.55 if shape in {'band','tight','tiny'} else .515
        span=z.uniform(1-coeff,1+coeff,size=(2,n))
        if shape=='tiny':span=z.uniform(.72,1.28,size=(2,n))
        left,right=np.rint(span*half*n).astype(np.int64)
        lo[order]=np.maximum(0,np.arange(n)-left)
        hi[order]=np.minimum(n-1,np.arange(n)+right)
    else:
        count=round(n*np.clip(f+z.uniform(-.025,.025),.01,.99))
        pick=z.permutation(n)[:count]
        u=order[pick]
        if half:
            bound=max(1,round(n*half))
            a=z.integers(0,np.minimum(pick,bound)+1)
            b=z.integers(0,np.minimum(n-1-pick,bound)+1)
            lo[u]=pick-a;hi[u]=pick+b
        else:
            lo[u]=z.integers(0,pick+1)
            hi[u]=z.integers(pick,n)
    return lo,hi

def graph(order,d,z):
    n=len(order);style=d['shape']
    degree=float(d['degree'])
    if degree==0:return []
    w=.022 if style=='chain' else .064
    if d['group']=='V3':w*=1.3
    goal=min(4930,n*(n-1)//2,round(n*degree*z.uniform(1-w,1+w)))
    E=set()
    if style=='chain':
        lanes=max(3,round(n*z.uniform(.0254,.0318)))
        labels=np.concatenate((np.arange(lanes),z.integers(0,lanes,n-lanes)))
        z.shuffle(labels)
        tail=[-1]*lanes
        for j,c in enumerate(labels):
            if tail[c]!=-1:E.add((tail[c],j))
            tail[c]=j
    radius=max(3,round(n*z.uniform(.174,.224)))
    if style=='local':
        assert goal<radius*(n-1)-radius*(radius-1)//2
    # Draw edges in latent position space, then translate and independently
    # randomize their serialization. With local links, clip the right tail.
    for _ in range(100):
        if len(E)>=goal:break
        count=max(32,(goal-len(E))*2)
        if style=='local':
            left=z.integers(0,n-1,count)
            right=np.minimum(n-1,left+z.integers(1,radius+1,count))
        else:
            a,b=z.integers(0,n,size=(2,count))
            left,right=np.minimum(a,b),np.maximum(a,b)
        for i,j in zip(left.tolist(),right.tolist()):
            if i!=j:E.add((i,j))
            if len(E)==goal:break
    assert len(E)==goal
    row=[(int(order[i]),int(order[j]))for i,j in sorted(E)]
    z.shuffle(row)
    return row

def costs(j,L,path,d,z):
    tok=j[:,1];fee=j[:,2];out=j[:,3]
    fixed=L*int(fee.sum())+int(tok@out)
    prod=np.outer(tok,fee)
    base=fixed+int(np.tril(np.minimum(prod,prod.T),-1).sum())
    bill=fixed+int((np.cumsum(tok[path])-tok[path])@fee[path])
    amp=.27 if d['group']=='V3' else .125
    extra=round(float(d['headroom'])*z.uniform(1-amp,1+amp)*1000000)
    nominal=(base*(1000000+extra)+999999)//1000000
    # This explicit floor guarantees a witness without redrawing a case.
    reserve=int(z.integers(30,350))
    B=max(nominal,(bill*(1000000+reserve)+999999)//1000000)
    assert 0<base<=bill<=B<=10**15
    return base,bill,B,nominal

def matrices(d,j,order,z):
    n=len(j);kind=d['reward'];shape=(n,n)
    x,y=z.random(shape),z.random(shape)
    if kind in {'spike','shelf'}:
        free=kind=='spike'
        rate=z.uniform(8.6,11.6)if free else z.uniform(4.7,7.3)
        high=z.random(shape)<min(.17,rate/n)
        roof=z.uniform(91.5,97.5)
        spread=min(15.,z.uniform(420,780)/n)
        g=np.where(high,roof-x*spread,x*(z.uniform(53.,57.)if free else z.uniform(57.,63.)))
        center=z.uniform(.432,.583)if free else z.uniform(.375,.496)
        r=center+(y-.5)*z.uniform(.64,.702)+(g-30)*(.00024 if free else -.00125)
    elif kind in {'paired','skew'}:
        paired=kind=='paired'
        bulk=associate(x,x.T,z.uniform(.018,.033))
        if paired:
            bulk*=z.uniform(64.,68.);highfrac=z.uniform(5.6,7.2)/n
        else:
            bulk=bulk**z.uniform(1.38,1.53)*z.uniform(68.,73.);highfrac=z.uniform(4.0,5.5)/n
        p=min(.195,highfrac)
        share=z.uniform(.23,.34)if paired else z.uniform(.16,.25)
        a=z.random(shape)<.5*p*share
        spikes=a|a.T|(z.random(shape)<p*(1-share))
        tall=z.uniform(68 if paired else 71,94.8,size=shape)
        g=np.where(spikes,tall,bulk)
        center=z.uniform(.36,.49)if paired else z.uniform(.368,.577)
        r=center+z.uniform(.644,.694)*(y-.5)-.00128*(g-32)
    elif kind=='row':
        w=z.uniform(16.,20.)
        g=(100-w)*x+w*z.random((n,1))
        r=z.uniform(.325,.49)+.669*(y-.5)+.000185*(g-50)
    elif kind in {'range','trade','lowrisk'}:
        high=z.random(shape)<z.uniform(.135,.168)
        g=np.where(high,79.+21.*x,z.uniform(68.,72.)*x)
        if kind=='trade':
            r=.0089*g+.013+z.uniform(.25,.343)*(y-.5)
        elif kind=='lowrisk':
            r=z.uniform(.122,.163)*y
        else:
            r=y*np.where(high,z.uniform(.565,.641),z.uniform(.926,.974))
    elif kind=='capped':
        rare=z.random(shape)<z.uniform(.025,.048)
        g=np.where(rare,26*x,24.+z.uniform(50.,54.)*x)
        r=.43+(y-.5)*.851-.00158*(g-48)
    elif kind in {'ribbon','decoy'}:
        # Directed high-gain fragments on a SECOND latent order, plus
        # independent random decoys. Do not mark a complete witness.
        trap=kind=='decoy'
        if trap:
            mid=z.random(shape)<z.uniform(.081,.102)
            g=np.where(mid,20+10*x,1.03*x)
            r=y-.00225*(g-3)
        else:
            g=x*z.uniform(43.,49.)
            r=.464+z.uniform(.912,.942)*(y-.5)-.00162*(g-23)
        latent=np.argsort(np.arange(n)+z.normal(0,n*(.36 if trap else .157),n))
        trail=order[latent]
        mark=z.random(shape)<z.uniform(.13,.265)/n
        keep=z.permutation(n-1)[:int((n-1)*z.uniform(.764,.901))]
        mark[trail[keep],trail[keep+1]]=True
        # The construction witness itself receives no special reward.
        mark[order[:-1],order[1:]]=False
        g[mark]=z.uniform(79.,100.,int(mark.sum()))
        r[mark]=z.uniform(0.,.116,int(mark.sum()))
    else:raise ValueError(kind)
    if d['group']=='V3':
        # Independent transfer suite. Permit small task or domain effects.
        a=j[:,0]/(1000. if kind=='decoy'else 100000.)
        h=z.integers(0,int(z.integers(5,14)),n)
        same=(h[:,None]==h[None,:])
        boost=z.uniform(.4,2.4)if kind!='decoy'else .085
        g+=boost*(same.astype(float)-.12)+.5*boost*(a[None,:]-.5)
        r+=.029*(a[:,None]-.5)-.011*same
    np.fill_diagonal(g,0);np.fill_diagonal(r,0)
    return (np.rint(np.clip(g,0,100)*1000).astype(np.int32),
            np.rint(np.clip(r,0,1)*1000).astype(np.int32))

DEC=[f'{v//1000}.{v%1000:03d}'for v in range(100001)]

def encode(n,L,B,j,g,r,edges,lo,hi):
    body=[f'{n} {L} {B}']
    body.extend(f'{DEC[q]} {tok} {p} {f}'for q,tok,p,f in j.tolist())
    for a in (g,r):
        for row in a:body.append(' '.join(DEC[v]for v in row.tolist()))
    body.append(str(len(edges)))
    body.extend(f'{u+1} {v+1}'for u,v in edges)
    body.extend(f'{a+1} {b+1}'for a,b in zip(lo.tolist(),hi.tolist()))
    return ('\n'.join(body)+'\n').encode('ascii')

def instance(key,case,slot,n,d):
    def z(label):return rng(key,case+'-'+label)
    L,j=jobs(n,d,z('agents'))
    path=latent(d,j,z('position'))
    edges=graph(path,d,z('dependencies'))
    lo,hi=windows(path,d,z('windows'))
    base,bill,B,nominal=costs(j,L,path,d,z('budget'))
    g,r=matrices(d,j,path,z('arcs'))
    body=encode(n,L,B,j,g,r,edges,lo,hi)
    witness=(' '.join(str(x+1)for x in path.tolist())+'\n').encode('ascii')
    meta=dict(case=case,group=d['group'],slot=slot,type=d['shape'],n=n,m=len(edges),sha256=digest(body),
        template=d['template'],reward=d['reward'],initial=L,budget=B,nominal=nominal,smith_cost=base,
        witness_cost=bill,witness_sha256=digest(witness),window_volume=int((hi-lo+1).sum()),complete_windows=int(((lo==0)&(hi==n-1)).sum()))
    return body,witness,meta

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('batch', choices=['I','J'])
    p.add_argument('--dest',type=Path,required=True)
    p.add_argument('--replay',action='store_true',help='regenerate in memory and compare existing files, without writing')
    a=p.parse_args()
    dest=a.dest
    if not __debug__:raise RuntimeError('Use Python without -O')
    if not a.replay:
        if any((dest/t).exists() for t in ['manifest.csv','inputs','witnesses']):raise FileExistsError('Use a fresh path')
        for t in ['inputs','witnesses']:(dest/t).mkdir(parents=True)
    def emit(name,b):
        path=dest/name
        if a.replay:assert path.read_bytes()==b,name
        else:
            with path.open('xb')as f:f.write(b)
    key=bytes.fromhex(SEEDS[a.batch])
    assert len(key)==32
    rows=[]
    for case,slot,n,d in schedule(key):
        body,witness,row=instance(key,case,slot,n,d)
        rows.append(row)
        emit(f'inputs/{case}.in',body)
        emit(f'witnesses/{case}.out',witness)
    assert len({r['n']for r in rows})==75
    f=io.StringIO()
    w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    raw=f.getvalue().encode('ascii');emit('manifest.csv',raw)
    assert digest(raw)==MANIFEST[a.batch], 'NumPy or environment changed; check manifest hash'
    print('replayed' if a.replay else 'generated',len(rows),'manifest_sha256',digest(raw))

if __name__=='__main__':main()
