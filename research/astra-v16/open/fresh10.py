from fresh import *
if __name__=='__main__':
 out=here/'fresh';path=root/'matrixdevelopment'/'inputs'
 if '--reuse' not in sys.argv:compile_variant(10)
 assert (root/'two10.cpp').read_text()==(here/'chain10.cpp').read_text().replace('o.passes=1;o.freeEnd','o.passes=2;o.freeEnd')
 scores={r['case']:r for r in csv.DictReader((here/'fresh.csv').open())}
 w=csv.writer(sys.stdout);w.writerow(['case','base','candidate','delta','cpu10','wall10','status10'])
 for m in csv.DictReader((out/'manifest.csv').open()):
    x=m['name'];f=path/(x+'.in');assert hashlib.sha256(f.read_bytes()).hexdigest()==m['sha256']
    r=run(f,10);a=float(scores[x]['base'])
    w.writerow([x,a,r[0],round(r[0]-a,10)]+list(r[1:]));sys.stdout.flush()
