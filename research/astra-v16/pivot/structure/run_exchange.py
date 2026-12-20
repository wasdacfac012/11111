from pathlib import Path
import sys,subprocess,tempfile,zipfile
exe=Path(sys.argv[1]).resolve()
with zipfile.ZipFile('parents.zip') as z,tempfile.TemporaryDirectory() as folder:
 print('case,anchor,parent_best,result,delta_parent,rounds,arcs,cycles,legal_visits,max_cycle,max_novel,result_novel,best3plus,novelty,best7plus,novelty7,wall',flush=True)
 for path in z.namelist():
    if not path.endswith('.in'):continue
    key=path.split('.')[0]
    f=Path(folder)/'pool'
    raw=z.read(path);f.write_bytes(z.read(path[:-2]+'pool'))
    out=subprocess.check_output([exe,f,sys.argv[2],key+'.route'],input=raw,timeout=4.3).decode().strip()
    print(key+','+out,flush=True)
