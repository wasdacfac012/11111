"""Independent full-enumeration checks for equal-length fragment GAP accounting."""
import itertools as it,random
R=random.Random(15243623)
total=strict=ties=flatcases=0
for case in range(360):
 length=R.randrange(1,4);k=R.randrange(2,6)
 a=R.randrange(0,3);p=a;slots=[];blocks=[]
 for q in range(k):
  slots.append(p);blocks.append(tuple(range(p,p+length)));p+=length+R.randrange(1,4)
 n=p+R.randrange(0,3);v=range(n)
 f=[R.randrange(1,32) for i in v]
 o=[f[i]*(1 if case%4==0 else R.randrange(0,11)) for i in v]
 fixed=R.randrange(1,2000)
 g=[[R.randrange(100001)for _ in v]for _ in v]
 r=[[R.randrange(1001)for _ in v]for _ in v]
 variable=set(it.chain.from_iterable(blocks));anchor=[i for i in v if i not in variable]
 u=[sum(o[i]for i in q) for q in blocks];p=[sum(f[i]for i in q)for q in blocks]
 def bill(order):
  B=fixed;cx=0
  for i in order:B+=cx*f[i];cx+=o[i]
  return B
 def link(seq,table):return sum(table[i][j]for i,j in zip(seq,seq[1:]))
 def moves(seq,table):
  z=0
  for h in slots:
   if h:z+=table[seq[h-1]][seq[h]]
   if h+length<n:z+=table[seq[h+length-1]][seq[h+length]]
  return z
 original=list(v);b0=bill(v);lg0=link(original,g)-moves(original,g);lr0=link(original,r)-moves(original,r)
 const=bill(anchor)+sum(bill(B)-fixed for B in blocks)
 orient=[]
 for i,j in it.combinations(range(k),2):
  if u[i]*p[j]>u[j]*p[i]:i,j=j,i
  const+=u[i]*p[j]
  orient.append((i,j,u[j]*p[i]-u[i]*p[j]))
 for ids in it.permutations(range(k)):
  seq=original[:];at={b:i for i,b in enumerate(ids)};U=const
  for a,j in enumerate(ids):
   s=slots[a];seq[s:s+length]=blocks[j]
   U+=sum(o[i] for i in anchor if i<s)*p[j]+u[j]*sum(f[i]for i in anchor if i>s)
  U+=sum(w*((at[j]<i+1)+(at[i]>=i+1))for i,j,w in orient)
  exact=bill(seq)
  assert U>=exact
  if ids==tuple(range(k)):assert U==exact==b0
  if case%4==0:assert U==exact
  assert lg0+moves(seq,g)==link(seq,g)
  assert lr0+moves(seq,r)==link(seq,r)
  total+=1;strict+=U>exact;ties+=U==exact
 flatcases+=case%4==0
print(f'PASS 360 fragment fixtures; feasible fragment assignments {total}; strict {strict}; equal {ties}; flat fixtures {flatcases}')
