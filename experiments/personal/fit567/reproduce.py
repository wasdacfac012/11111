"""从已有归档重建训练数据，在临时目录核对系数。"""
import json, os, shutil, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
here = Path(__file__).resolve().parent
source = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else here.parent
def run(folder, *args, **kwargs):
    subprocess.run(args, cwd=folder, check=True, env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'), **kwargs)
def hashes(path):
    return {x.split()[0] for x in path.read_text().splitlines()}
known = hashes(source/'fixed.sha256') | hashes(source/'independent/N358/validation.sha256')
with TemporaryDirectory() as temp:
    work = Path(temp)
    data = work/'value_fit'
    data.mkdir()
    run(work, sys.executable, here/'build.py')
    run(work, 'g++', '-std=c++17', '-O3', '-ffunction-sections', '-Wl,--gc-sections', work/'collect.cpp', '-o', work/'collect')
    run(work, 'g++', '-std=c++17', '-O3', source/'local_scorer.cpp', '-o', work/'local_scorer')
    for tag, seed in [('N303', '2276894046023'), ('N335', '74969098894817')]:
        prior = source/'independent'/tag
        orders = json.loads((prior/(tag+'.orders.json')).read_text())
        case = work/tag
        case.mkdir()
        shutil.copy2(source/'profiles.csv', case)
        shutil.copy2(work/'local_scorer', case)
        run(case, sys.executable, source/'generate.py', 'validation', seed)
        assert (case/'validation.sha256').read_bytes() == (prior/'validation.sha256').read_bytes()
        assert len(orders) == 75
        for path in sorted((case/'validation').glob('*.in')):
            h = sha256(path.read_bytes()).hexdigest()
            assert h not in known
            known.add(h)
            refs = []
            for key in sorted(orders):
                if key.startswith(path.stem+'_'):
                    out = case/(key+'.out')
                    out.write_text(orders[key].strip()+'\n')
                    refs.append(out)
            assert len(refs) == 3
            with path.open('rb') as inp, (data/(tag[1:]+'_'+path.stem+'.bin')).open('wb') as out:
                run(work, work/'collect', *refs, stdin=inp, stdout=out)
    if len(sys.argv)>2:
        shutil.copytree(data, Path(sys.argv[2]),dirs_exist_ok=True)
        sys.exit(0)
    run(work, sys.executable, here/'train.py')
    assert (data/'weights').read_text() == (here/'weights').read_text()
    print('50 个输入均与固定组、N358 独立组分离，三组参数核对通过')
