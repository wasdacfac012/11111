from seamcheck import *
n=6
edges={(1,3):40,(3,5):20,(5,6):95,(6,2):95,(2,4):35,(1,5):50,(2,3):35,(3,4):45}
lines=['6 100 1000000']+['12 100 20 2']*n
lines+=[' '.join(str(edges.get((i+1,j+1),0))for j in range(n)) for i in range(n)]
lines+=['0 0 0 0 0 0']*n+['1','3 6']+['1 6']*n
w=P/'seamcounter.seed';w.write_text('1 2 3 4 5 6\n')
u=P/'seamcounter.data';u.write_text('\n'.join(lines)+'\n')
it=tuple(range(1,n+1))
def value(lst):return sum(edges.get(z,0)for z in zip(lst,lst[1:]))
s=sorted([(value(v),v)for v in permutations(it) if v.index(3)<v.index(6) and admissible(v,{x:x-1 for x in it})],reverse=True)
z=subprocess.run([P/'seam','0.8','0',w],input=u.read_bytes(),capture_output=True,check=True)
seq=[int(x)for x in z.stdout.split()]
print(z.stderr.decode());print('global on admissible topology',s[:3],'compressed',value(seq),seq)
