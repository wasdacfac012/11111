from pathlib import Path
import csv,zipfile
lines=Path('../../../scratch/I/inputs/V004.in').read_text().splitlines()
n,start,B=map(int,lines[0].split())
tasks=[list(map(int,r.split()[1:])) for r in lines[1:n+1]]
q=1+3*n;m=int(lines[q]);prec=[tuple(map(int,t.split()))for t in lines[q+1:q+1+m]]
win=[(0,0)]+[tuple(map(int,t.split()))for t in lines[q+1+m:]]
parents=[]
for order in zipfile.ZipFile('portal.zip').read('V004.parents').decode().splitlines():
 row=[0]+list(map(int,order.split()))+[0]
 parents.append(dict(zip(row,row[1:])))
M=[set(x[u]for x in parents)for u in range(n+1)]
z=[[0]*5 for _ in range(3)]
p=[-1]*(n+1)
def dfs(i,mask,b):
 if i<n+1:
  cand=M[i] if b==2 else range(n+1)
  for j in cand:
   if mask>>j&1:continue
   p[i]=j;dfs(i+1,mask|1<<j,b+(j not in M[i]))
  return
 z[b][0]+=1;u=p[0];v=[]
 while u:v.append(u);u=p[u]
 if len(v)!=n:return
 z[b][1]+=1
 if any(v.index(x)>v.index(y) for x,y in prec):return
 z[b][2]+=1
 if any(not win[x][0]<=i<=win[x][1] for i,x in enumerate(v,1)):return
 z[b][3]+=1;t=start;c=0
 for x in v:
  a,f,g=tasks[x-1];c+=t*f+a*g;t+=a
 z[b][4]+=c<=B
dfs(0,0,0)
r=list(csv.DictReader(open('portal.csv')))
for b in range(3):
 a=[i for i in r if i['case']=='V004' and i['layer'].startswith(str(b))]
 assert z[b]==[sum(int(i['coverage_'+k])for i in a)for k in ['tried','single','pre','window','feasible']]
print('PASS V004 explicit row permutations counts [matchings, single, precedence, window, budget]',z)
