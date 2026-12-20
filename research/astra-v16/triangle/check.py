import sys,pathlib,subprocess,csv,time,resource,json
root=pathlib.Path(sys.argv[1]).resolve()
tag=sys.argv[2]; dest=pathlib.Path(__file__).parent/tag
dest.mkdir(exist_ok=True)
ids=[r['case'][1:]for r in csv.DictReader((root/'I/manifest.csv').open())if r['type']=='chain']
with open(dest/'report.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','base','tri','delta','cpu_base','cpu_tri','time_base','time_tri'])
 for i in ids:
    inp=root/('I/inputs/V'+i+'.in');points=[];cpu=[];elapsed=[]
    for v in ['base',tag]:
       out=dest/(v+i+'.out')
       with out.open('wb')as sink,inp.open('rb')as fi:
        a=resource.getrusage(resource.RUSAGE_CHILDREN);t=time.time()
        r=subprocess.run([str(root/(v+'.chain')),'auto','4.12','15076213','x','diag=1','passes=1','freeEnd=0','width=1600'],stdin=fi,stdout=sink,stderr=subprocess.PIPE)
        elapsed.append(time.time()-t);b=resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu.append(b.ru_utime+b.ru_stime-a.ru_utime-a.ru_stime)
        (dest/(v+i+'.log')).write_bytes(r.stderr)
        if r.returncode:raise ValueError(r.stderr[:200])
       s=subprocess.check_output([root/'Astra_research/reproduce/local_scorer',inp,out]).decode()
       points.append(float(s.split('points: ')[1]))
    vals=[i,*points,points[1]-points[0],*cpu,*elapsed];print(*vals,flush=True);w.writerow(vals);f.flush()
