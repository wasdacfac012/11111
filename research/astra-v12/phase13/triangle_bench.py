#!/usr/bin/env python3
"""Development/geometry audit only; not a solver benchmark or official blind score."""
import argparse, csv, glob, pathlib, subprocess, sys, time
p=argparse.ArgumentParser()
p.add_argument('--inputs', default='phase12/dev/inputs/*.in')
p.add_argument('--out', default='phase13/triangle_dev.csv')
p.add_argument('--cuts', type=int, default=100)
p.add_argument('--sweeps', type=int, default=2)
p.add_argument('--seconds', type=float, default=.5)
p.add_argument('--audit', action='store_true')
args=p.parse_args()
fields='n,chains,budget,root,final,extra,cuts,updates,positive_updates,insert_gain,coord_gain,pair_solves,triangle_scans,marginal_checks,legal_routes,exact,internal_s'.split(',')
with open(args.out,'w',newline='') as f:
 w=csv.DictWriter(f, fieldnames=['case','status','wall_s',*fields,'error'])
 w.writeheader()
 for path in sorted(glob.glob(args.inputs)):
  begin=time.monotonic()
  command=['taskset','-c','3','phase13/bin/AstraTriangle',str(args.cuts),str(args.sweeps),str(args.seconds)]
  if args.audit: command+=['--exhaust']
  row={'case':pathlib.Path(path).stem}
  try:
   with open(path,'rb') as inp: r=subprocess.run(command,stdin=inp,capture_output=True,timeout=max(5,args.seconds+4))
   vals=r.stdout.decode().strip().split(',')
   row.update(status=r.returncode, error=r.stderr.decode().strip())
   if r.returncode==0:
    if len(vals)!=len(fields):raise ValueError('invalid CSV '+str(vals))
    row.update(zip(fields,vals))
  except Exception as e:row.update(status='failure',error=str(e))
  row['wall_s']=time.monotonic()-begin
  w.writerow(row);f.flush()
  print(row['case'],row.get('extra'),row.get('cuts'),row['status'],file=sys.stderr)
