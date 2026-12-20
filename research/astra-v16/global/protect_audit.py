import csv,zipfile,sys,subprocess
from pathlib import Path
from decimal import Decimal
base=Path(sys.argv[1]).resolve();src=base/'global/fresh'
with zipfile.ZipFile('protect.zip','w',zipfile.ZIP_DEFLATED) as archive,open('protect.csv','w') as f:
 w=csv.writer(f);w.writerow(['id','family','initial','joined','baseline','forward','backward','tail','regret','middle','tail_regret','internal_s','verified_best','delta_initial','delta_joined','delta_v15'])
 for i,row in enumerate(csv.DictReader(open('joined.csv')),1):
   inp=src/f'{i}.in';sol=src/f'{i}.protect';log=src/f'{i}.protectlog'
   for p in (sol,log):archive.write(p,p.name)
   run=subprocess.run([base/'Astra_research/reproduce/local_scorer',inp,sol],capture_output=True,text=True)
   score=Decimal(run.stdout.split('points: ')[1]) if run.returncode==0 else Decimal(0)
   w.writerow([i,row['family'],row['initial'],row['candidate'],row['baseline'],*log.read_text().split(),score,score-Decimal(row['initial']),score-Decimal(row['candidate']),score-Decimal(row['baseline'])])
