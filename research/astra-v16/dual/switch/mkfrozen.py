from pathlib import Path
s=Path('develop.py').read_text()
s=s[:s.index('    candidates=')]+'''    with zipfile.ZipFile('../orbit/orbit.zip') as z:
       for line in z.read('orbit'+k+'.parents').decode().splitlines():
          yield line
'''+s[s.index('w=csv.writer'):]
s=s.replace("w.writerow('case", "head='case").replace(".split(','))\nbranch=", ".split(',')\nbranch=")
s=s.replace("with zipfile.ZipFile(branch+'.zip'",'''if branch in ('path','path2','choices'):head[9:18]="runs,nodes,score_bounds,leaves,wins,structural_blocks,max_variables,cutoffs,internal".split(',')
if branch=='interval':head[9:18]="components,subsets,mixed,valid,wins,valid_mixed,max_variables,bad_cycle,internal".split(',')
w.writerow(head)
with zipfile.ZipFile(branch+'_frozen.zip' ''')
Path('frozen.py').write_text(s)
