from pathlib import Path
s=Path('path.cpp').read_text()
s=s[:s.index(' void dfs(')]+Path('propagate.inc').read_text()+s[s.index(' void solve('):]
s=s[:s.index('    after[k][0]=after[k][1]=0;',s.index(' void solve('))]+'''    stop=node+steps;
    fill_n(chosen,k,-1);
    dfs2(0,init);
'''+s[s.index('    fail+=node>=stop;'):]
s=s.replace('s.solve(rng,16000);','s.solve(rng,350);')
Path('path2.cpp').write_text(s)
Path('check_path2.cpp').write_text(Path('check_path.cpp').read_text().replace('path.cpp','path2.cpp'))
