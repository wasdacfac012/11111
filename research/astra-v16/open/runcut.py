from pathlib import Path
import re,csv,sys,subprocess as sp,resource
root=Path('../../scratch').resolve()
out=Path('cut-dev');out.mkdir(exist_ok=True)
def limit():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
w=csv.writer(sys.stdout)
w.writerow('case base direct conditional baseline_delta conditional_delta status'.split())
for r in csv.DictReader(open('fixed6.csv')):
 if r["case"].startswith("S"):continue
 x=r['case'];input=root/'I'/'inputs'/('V'+x+'.in');score=root/'Astra_research'/'reproduce'/'local_scorer'
 p=sp.run([root/'cut-open','240','15076213'],input=input.read_bytes(),capture_output=True,preexec_fn=limit)
 tag=out/x;tag.with_suffix('.log').write_bytes(p.stderr);tag.with_suffix('.out').write_bytes(p.stdout)
 q=sp.run([score,input,tag.with_suffix('.out')],text=True,capture_output=True)
 tag.with_suffix('.verdict').write_text(q.stdout+q.stderr)
 ok=p.returncode==0 and q.returncode==0 and q.stdout.startswith('valid: yes')
 val=float(q.stdout.split()[-1])if ok else 0.
 direct=float(re.findall(r'linecut mode=1 .*? score=([\d.]+)',p.stderr.decode())[0])if ok else 0.
 a=float(re.search(r'p0 .* best([.0-9]+)',Path(f'fixed6/{x}0.log').read_text())[1])
 w.writerow([x,a,direct,val,direct-a,val-a,'OK'if ok else 'bad']);sys.stdout.flush()
