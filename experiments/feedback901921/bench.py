"""Score a complete solver with the frozen 25 x 3 plan and the supplied local_scorer."""
import csv, hashlib, os, random, subprocess, sys, time, re, multiprocessing as mp, fcntl, shutil
from pathlib import Path
from decimal import Decimal
SEEDS = (20261208, 4018813, 7388503)
SCORER = "b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e"
def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def build(path):
    subprocess.run(['g++', '-O3', '-std=c++17', str(path)+'.cpp', '-o', path], check=True)
def worker(cpu):
    os.sched_setaffinity(0,{cpu})
    while True:
        with (root/'progress').open('r+') as f:
            fcntl.flock(f,fcntl.LOCK_EX)
            i=int(f.read())
            if i>=len(tasks):return
            f.seek(0);f.write(str(i+1));f.truncate();f.flush()
        path,seed=tasks[i]
        out=root/(path.stem+'_'+str(seed)+'.out')
        before=time.monotonic()
        with path.open('rb') as src,out.open('wb') as dst,out.with_suffix('.log').open('wb') as log:
            try:
                rc=subprocess.run([root/'solver',str(seed)],stdin=src,stdout=dst,stderr=log,timeout=10).returncode
            except subprocess.TimeoutExpired:rc=-1
        wall=time.monotonic()-before
        result=subprocess.run(['./local_scorer',path,out],capture_output=True,text=True)
        out.with_suffix('.score').write_text(result.stdout)
        valid='valid: yes' in result.stdout and result.returncode==0 and rc==0
        points=re.search(r'points: ([\d.]+)',result.stdout)[1] if valid else '0'
        with (root/'runs.csv').open('a') as f:
            fcntl.flock(f,fcntl.LOCK_EX)
            csv.writer(f,lineterminator='\n').writerow([path.stem,seed,points,int(valid),round(wall,5),cpu,sha(out)])
            f.flush()
def summary(folder):
    rows=list(csv.DictReader((Path(folder)/'runs.csv').open()))
    assert len(set((r['case'],r['seed']) for r in rows))==len(rows)==75
    scores=[sum(Decimal(r['points']) for r in rows if int(r['seed'])==seed) for seed in SEEDS]
    mean=sum(scores)/len(scores)
    print(folder,*scores,'mean',mean,'valid',sum(int(r['valid']) for r in rows),'wall',max(float(r['wall']) for r in rows),flush=True)
    return mean
if __name__=='__main__':
    source,dest,*compare=sys.argv[1:]
    root=Path(dest)
    suite=os.getenv('SUITE','fixed')
    if suite not in ('fixed','sibling1','sibling2','sibling3','sibling4'):
        raise ValueError('未知输入组')
    manifest=Path(suite+'.sha256')
    if root.exists():
        if sha(root/'source.cpp')!=sha(source) or (root/'suite.sha256').read_bytes()!=manifest.read_bytes():
            raise ValueError('输出目录已用于其他源码或输入，请使用新目录')
    for ref in compare:
        if (Path(ref)/'suite.sha256').read_bytes()!=manifest.read_bytes():
            raise ValueError('不能比较两套不同输入')
    if not root.exists():
        root.mkdir(parents=True)
        shutil.copyfile(manifest,root/'suite.sha256')
        assert sha('local_scorer.cpp')==SCORER
        if not Path('local_scorer').is_file():build('local_scorer')
        paths=[]
        for row in manifest.read_text().splitlines():
            digest,file=row.split()
            assert sha(file)==digest
            paths.append(Path(file))
        assert len(paths)==len(set(paths))==25
        code=Path(source).read_text()
        shutil.copyfile(source,root/'source.cpp')
        assert code.count('int main(){')==1
        code=code.replace('int main(){','int main(int argc, char** argv){\nif(argc>1)routing::state=strtoull(argv[1],nullptr,10);')
        if 'uint64_t qQ=20261208' in code:code=code.replace('routing::state=strtoull','routing::qQ=strtoull')
        (root/'solver.cpp').write_text(code)
        build(root/'solver')
        tasks=[(file,seed) for seed in SEEDS for file in paths]
        random.Random(127001).shuffle(tasks)
        (root/'progress').write_text('0')
        (root/'runs.csv').write_text('case,seed,points,valid,wall,cpu,sha256\n')
        cpus=list(map(int,os.environ['CPUS'].split(','))) if 'CPUS' in os.environ else sorted(os.sched_getaffinity(0))[:4]
        with mp.get_context('fork').Pool(len(cpus)) as pool:pool.map(worker,cpus)
    v=summary(root)
    for ref in compare:print('delta',v-summary(ref),flush=True)
