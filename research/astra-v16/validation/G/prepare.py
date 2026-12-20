"""One new ordinary and one new stress panel. Entropy source is the previous archived commit."""
from pathlib import Path
import sys,hashlib,csv,os
v=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(v))
import generate,stress
commit='90faf49d3ef651311a6d063c95f85b7b2184ee3a'
base=int(commit[:8],16)
stress.SEED=int(commit[8:16],16)
work=Path(sys.argv[1]).resolve()
scorer=Path(sys.argv[2]).resolve()
work.mkdir(exist_ok=False,parents=True);os.chdir(work)
Path('local_scorer').symlink_to(scorer)
Path('profiles.csv').write_bytes((v/'profiles.csv').read_bytes())
print('seed',base,stress.SEED,flush=True)
Path('ordinary').mkdir()
for x in csv.DictReader(open('profiles.csv')):
 generate.build(x,base,Path('ordinary')/(x['point'].zfill(2)+'.in'))
sys.argv=['stress','stressG'];stress.main()
fp=Path('inputs.sha256')
fp.write_text(generate.manifest('ordinary')+generate.manifest('stressG'))
print('digest', hashlib.sha256(fp.read_bytes()).hexdigest())
