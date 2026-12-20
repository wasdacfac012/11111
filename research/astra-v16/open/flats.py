from pathlib import Path
import os,sys
steps=int(sys.argv[1])
variants=tuple(map(int,sys.argv[2:]))
exec(Path('pair.py').read_text().split('def transform',1)[0])
for v in variants:
 run(['g++','-O3','-std=c++17','-march=native','-DTRACE','-DREP='+str(steps),f'flat{v}.cpp','-o',root/f'flat{v}'],check=True)
exec('scorer='+Path('pair.py').read_text().split('scorer=',1)[1].split("out=Path('fixed6')")[0].replace("f'fix{variant}'","f'flat{variant}'"))
out=Path('flats'+str(steps))
out.mkdir(exist_ok=True)
w=csv.writer(sys.stdout)
w.writerow(['case']+[f'{key}{v}' for key in 'score cpu wall status'.split() for v in variants])
for idx,case in enumerate(('002','003','012','018','021','058','059')):
 r={v:solve(case,v,out) for v in (variants if idx%2==0 else variants[::-1])}
 w.writerow([case]+[r[v][k] for k in range(4) for v in variants])
 sys.stdout.flush()
