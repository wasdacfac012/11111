from pathlib import Path
import csv,sys,subprocess as sp,re
import itertools as it
root=Path(sys.argv[1]);exe=Path(sys.argv[2]).resolve();scorer=Path(sys.argv[3]).resolve()
root.mkdir(parents=True,exist_ok=True)
fixtures=[
 ('compensation',1,125,[20,0,0,0,20],[1]*5,{(1,2):30,(5,4):60}),
 ('unsupported',1,10000,[0,4,0,0,70],[900,1,1,100,1],{(2,1):50,(5,4):100}),
]
rows=[]
for name,L,B,O,P,G in fixtures:
 inp=root/(name+'.in')
 inp.write_text('\n'.join([f'5 {L} {B}']+[f'20 {o} {p} 1'for o,p in zip(O,P)]
    +[' '.join(str(G.get((i,j),0))for j in range(1,6))for i in range(1,6)]
    +['0 0 0 0 0']*5+['0','1 2','1 2','3 3','4 5','4 5'])+'\n')
 anchor=root/(name+'.anchor');anchor.write_text('1 2 3 4 5\n')
 def audit(q):
    r=sp.run([scorer,inp,q],capture_output=True,text=True)
    pat=r'^points: (.+)$';v=re.search(pat,r.stdout,re.M)
    bill=re.search(r'^cost: (.+)$',r.stdout,re.M)
    return (int(r.returncode==0),float(v.group(1)) if v else 0.,bill.group(1) if bill else '')
 for i,(u,v) in enumerate(it.product(((1,2),(2,1)),((4,5),(5,4)))):
    q=root/(name+f'.cart{i}');q.write_text(' '.join(map(str,(*u,3,*v)))+'\n')
    rows.append((name,f'oracle{i}',q.read_text().strip(),*audit(q),''))
 for mode in ['one','nodebt','pair']:
    q=root/(name+f'.{mode}')
    r=sp.run([exe,anchor,'4','97','1',mode,'random','8','0:2','3:5'],stdin=inp.open(),capture_output=True,text=True,check=True)
    q.write_text(r.stdout)
    rows.append((name,mode,r.stdout.strip(),*audit(q),r.stderr.strip()))
 e={r[1]:r for r in rows if r[0]==name}
 assert e['pair'][2]==('2 1 3 5 4' if name=='compensation' else '2 1 3 4 5'),e
 assert e['pair'][4]==max(x[4]for k,x in e.items() if k.startswith('oracle'))
 if name=='compensation':assert e['one'][4]==e['nodebt'][4]==e['oracle0'][4] and e['pair'][4]>e['one'][4]
with (root/'scores.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['fixture','method','route','valid','score','bill','metrics']);w.writerows(rows)
for r in rows:print('\t'.join(map(str,r[:6])))
