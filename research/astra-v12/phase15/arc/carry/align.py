from probe import *
def align(x,y,lane):
 n=len(x);k=max(lane)+1
 def build(x):
  z=[0]*k;seq=[z]
  for i in x:z=z[:];z[lane[i]]+=1;seq.append(z)
  return seq
 A=build(x);B=build(y)
 prev=[10**100]*(n+1)
 for i in range(n+1):
  cur=[]
  for j in range(n+1):
   v=math.prod(abs(a-b)+1 for a,b in zip(A[i],B[j]))
   cur.append(max(v,min(prev[j],cur[-1] if j else (0 if not i else 10**100))))
  prev=cur
 return prev[-1]
def run():
 rows=[]
 with tempfile.TemporaryDirectory()as td:
  geo=Path(td)/'geo'
  for row in csv.DictReader(open(d.parent/'cold.csv')):
   c=row['case'];inp,anch,others=samples(c)
   subprocess.run([sys.argv[1],str(anch),'0','.0000001',str(geo)],input=inp.read_bytes(),capture_output=True,check=True)
   lane=list(map(int,geo.read_text().splitlines()[0].split()))
   for desc,o in others.items():
    if get(anch)==get(o):continue
    v=align(get(anch),get(o),lane);rows.append(dict(case=c,source=desc,peak=v));print(c,desc,v,flush=True)
 with open(d/'align.csv','w')as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':run()
