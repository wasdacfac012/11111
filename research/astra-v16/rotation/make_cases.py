"""Independent simulation, cross-profile, no solver outputs used for selection."""
from pathlib import Path
import os,sys,csv,hashlib
P=Path(__file__).resolve().parents[1]/'validation'
sys.path.insert(0,str(P))
import generate,stress
root=Path(sys.argv[1]).resolve()
root.mkdir(exist_ok=True)
os.chdir(root)
cases=list(csv.DictReader((P/'profiles.csv').open()))
for label,seed in [('dev',677104518),('test',710314395)]:
    folder=root/label
    folder.mkdir()
    paths=[]
    for i,j in enumerate([14,15,17,4,12]):
        d=cases[j-1];path=folder/(d['family']+'.in')
        generate.build(d,seed,path);paths.append(path)
    stress.SEED=seed+5002
    for i,mode in enumerate(stress.MODES):
        path=folder/(mode+'.in')
        stress.build(i+1,[180,235,280,350,400][i],mode,path);paths.append(path)
    sums=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.name+'\n' for p in paths)
    (folder/'inputs.sha256').write_text(sums)
