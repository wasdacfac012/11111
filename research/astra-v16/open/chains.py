from pathlib import Path
import os,sys
width=int(sys.argv[1])
variants=tuple(map(int,sys.argv[2:]))
exec(Path('pair.py').read_text().split('def transform',1)[0])
for v in variants:
 run(['g++','-O3','-std=c++17','-march=native','-DLIMITWORK='+str(width),f'chain{v}.cpp','-o',root/f'chain{v}'],check=True)
exec('scorer='+Path('pair.py').read_text().split('scorer=',1)[1].split("out=Path('fixed6')")[0].replace("f'fix{variant}'","f'chain{variant}'"))
out=Path('chain'+str(width))
out.mkdir(exist_ok=True)
w=csv.writer(sys.stdout)
w.writerow(['case']+[f'{key}{v}' for key in 'score cpu wall status'.split() for v in variants])
for idx,case in enumerate(('001','006','015','020','025','054','072')):
 r={v:solve(case,v,out) for v in (variants if idx%2==0 else variants[::-1])}
 w.writerow([case]+[r[v][k] for k in range(4) for v in variants])
 sys.stdout.flush()
