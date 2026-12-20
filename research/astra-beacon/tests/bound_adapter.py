import csv,sys,pathlib
p=pathlib.Path(sys.argv[1]);q=pathlib.Path(sys.argv[2]);q.mkdir(parents=True,exist_ok=False)
a=[]
for r in csv.DictReader((p/'runs.csv').open()):
 if r['arm']!='f15':continue
 z=dict(r);z['version']='control';z['root_ub']='';a.append(z)
 f=f"R{r['round']}_{r['case']}"
 (q/(f+'_control.out')).symlink_to((p/(f+'_f15.out')).resolve())
with (q/'runs.csv').open('w',newline='')as f:
 w=csv.DictWriter(f,list(a[0]));w.writeheader();w.writerows(a)
