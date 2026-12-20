#!/usr/bin/env python3
import csv, glob, pathlib, subprocess, time
headers='n,chains,cuts,budget,witness_bill,unpriced_root,priced_root,stronger,weaker,equal,max_delta,min_delta,mean_relative_delta,mean_relative_max'.split(',')
with open('phase13/triangle_trace_dev.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['case','status','wall_s',*headers,'error']);w.writeheader()
 for path in sorted(glob.glob('phase12/dev/inputs/*.in')):
  stem=pathlib.Path(path).stem
  start=time.monotonic()
  data={'case':stem}
  try:
   with open(path,'rb') as inp:r=subprocess.run(['taskset','-c','3','phase13/bin/AstraTriangleTrace',f'phase12/dev/witnesses/{stem}.out'],stdin=inp,capture_output=True,timeout=5)
   data.update(status=r.returncode,error=r.stderr.decode().strip())
   if r.returncode==0:data.update(zip(headers,r.stdout.decode().strip().split(',')))
  except Exception as e:data.update(status='failure',error=str(e))
  data['wall_s']=time.monotonic()-start
  w.writerow(data);f.flush();print(stem,data.get('stronger'),data.get('weaker'),data['status'])
