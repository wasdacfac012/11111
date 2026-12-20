"""Search project data for S03, or for matching S02 transforms, and verify completely.

The manifest is only used here to reconstruct the public benchmark, never by a solver.
Run "python3 -B phase15/reconstruct/recover.py" to audit the earlier local data.
Run "python3 -B phase15/reconstruct/recover.py /path/to/Astra_L10Fast_full.zip --verify" to rebuild.
"""
import argparse, csv,hashlib,importlib.util,json,os,re,subprocess,sys,tempfile,zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
ORIG=ROOT/'phase13/s03_recovery'
MLOCK=(ORIG/'S03.sha256').read_bytes()
SHA={name:h for h,name in map(str.split,MLOCK.decode().splitlines())}
PAR=list(csv.DictReader((ORIG/'fit.csv').open()))
META={r['原文件名']:r for r in csv.DictReader((ROOT/'old/Astra_V11_逐题对照.csv').open(encoding='utf-8-sig'))if r['试卷']=='S03'}
assert len(PAR)==len(META)==len(SHA)==25
assert all(META[name]['输入SHA256']==h for name,h in SHA.items())
def digest(x):return hashlib.sha256(x).hexdigest()
def inputs(folder):
 result={}
 for name,h in SHA.items():
  p=folder/'inputs'/name
  if p.is_file():result[name]=digest(p.read_bytes())==h
 return result
def verified_rebuild(zip_path, dest):
 assert zip_path.is_file()
 with zipfile.ZipFile(zip_path)as z:
  assert digest(z.read('inputs.sha256'))=='a34b7e1a9e3cc7e9a5ce8374dc0c36debc728be3328d4ab56fbc90093f747599'
  assert digest(z.read('local_scorer.cpp'))=='b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e'
 if dest.exists() and list(dest.iterdir()):raise FileExistsError(dest)
 dest.parent.mkdir(parents=True,exist_ok=True)
 with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
  child=Path(temp)/'verified'
  for script in ['rebuild.py','verify_inputs.py']:
   subprocess.run([sys.executable,'-B',str(ORIG/script),str(zip_path),str(child)],check=True)
  assert (child/'S03.sha256').read_bytes()==MLOCK
  assert inputs(child)=={name:True for name in SHA}
  child.rename(dest)
 print('Verified S03 and original scorer at',dest)
def search(paths):
 spec=importlib.util.spec_from_file_location('build',ORIG/'rebuild.py')
 mod=importlib.util.module_from_spec(spec)
 spec.loader.exec_module(mod)
 tally=dict(files=0,archives=0,members=0,in_files=0,unique_in_files=0,
            matching_n=0,matching_n_window=0,raw_s03_found=[],s02_found=[],archives_with_all_s02=[])
 seen=set()
 def check(name,b):
  if name.lower().endswith('.in'):tally['in_files']+=1
  if not 256<=len(b)<=9000000:return
  h=digest(b)
  if h in seen:return
  seen.add(h)
  if name.lower().endswith('.in'):tally['unique_in_files']+=1
  if h in SHA.values():tally['raw_s03_found'].append((name,h))
  hd=b[:150].splitlines()
  if not hd or not re.fullmatch(rb'[ \t]*[0-9]+[ \t]+[0-9]+[ \t]+[0-9]+[ \t]*',hd[0]):return
  n=int(hd[0].split()[0])
  if n not in {int(k['n']) for k in PAR}:return
  try:
   a=b.split()
   ix=3+4*n+2*n*n
   m=int(a[ix])
   if m<0 or len(a)!=ix+1+2*m+2*n:return
   tally['matching_n']+=1
   ww=list(map(int,a[-2*n:]))
   width=sum(ww[2*i+1]+1-ww[2*i] for i in range(n))/n**2
   for par in PAR:
    outname=f"S03-{int(par['case']):02d}.in"
    if int(par['n'])!=n or abs(float(META[outname]['平均窗宽比'])-width)>5.1e-8:continue
    tally['matching_n_window']+=1
    try:after=mod.make(b,par)
    except (AssertionError,IndexError,ValueError):continue
    if digest(after)==SHA[outname]:tally['s02_found'].append((name,outname))
  except (ValueError,IndexError):pass
 for root in paths:
  entries=sorted(root.rglob('*')) if root.is_dir() else [root]
  for p in entries:
   if not p.is_file() or p.is_symlink():continue
   tally['files']+=1
   if p.suffix.lower()=='.zip':
    tally['archives']+=1
    with zipfile.ZipFile(p)as z:
     names=set(z.namelist())
     if all(f'inputs/S02-{i:02d}.in' in names for i in range(1,26)):tally['archives_with_all_s02'].append(str(p))
     for zi in z.infolist():
      tally['members']+=1
      if not zi.is_dir() and zi.file_size<=9000000:
       check(str(p)+'!'+zi.filename,z.read(zi))
   elif p.stat().st_size<=9000000:check(str(p),p.read_bytes())
 return tally
if __name__=='__main__':
 if not __debug__:raise RuntimeError("Assertions are required")
 pa=argparse.ArgumentParser(description=__doc__)
 pa.add_argument('paths',type=Path,nargs='*')
 pa.add_argument('--dest',type=Path,default=HERE/'S03')
 pa.add_argument('--verify',action='store_true')
 a=pa.parse_args()
 if a.verify:
  if len(a.paths)!=1:pa.error('need one complete archive with --verify')
  verified_rebuild(a.paths[0],a.dest)
 else:
  p=a.paths or [ROOT/k for k in ['old','upload','phase12','phase13','phase14']]+sorted(ROOT.glob('Astra_V1[23]*.zip'))
  print(json.dumps(search(p),indent=2))
