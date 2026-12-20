import sys,subprocess as sp,csv,pathlib,resource
root=pathlib.Path('../../scratch')
def used():
 s=resource.getrusage(resource.RUSAGE_CHILDREN);return s.ru_utime+s.ru_stime
with open('finish.csv','w')as f:
 w=csv.writer(f);w.writerow('id stock trie delta stockCPU trieCPU'.split())
 for r in csv.DictReader(open(root/'I/manifest.csv')):
  if r['type']!='open':continue
  case=r['case'];src=root/('I/inputs/'+case+'.in')
  v=[];elapsed=[]
  for exe in ['stock','finish']:
   with src.open('rb')as inp:
    t=used();p=sp.run([root/(exe+'.word'),'120','15076213'],stdin=inp,capture_output=True,check=True)
    elapsed.append(used()-t)
   out=pathlib.Path(case+exe+'.out');out.write_bytes(p.stdout)
   out.with_suffix('.log').write_bytes(p.stderr)
   res=sp.check_output([root/'Astra_research/reproduce/local_scorer',src,out]).decode()
   v.append(float(res.split('points: ')[1]))
  line=[case,*v,v[1]-v[0],*elapsed]
  w.writerow(line);f.flush();print(*line,flush=True)
