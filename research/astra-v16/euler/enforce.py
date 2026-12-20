from pathlib import Path
s=Path('test.cpp').read_text().replace(' void precompute(){',Path('enforce.inc').read_text()+' void precompute(){')
s=s.replace('   take(v);','   take(enforce(v));').replace('++tours;take(path);','++tours;take(enforce(path));')
Path('guard.cpp').write_text(s)
Path('guard.py').write_text(Path('run.py').read_text().replace("Path('test')","Path('guard')").replace('dev.csv','guard.csv').replace('eulercold','eulerguard'))
