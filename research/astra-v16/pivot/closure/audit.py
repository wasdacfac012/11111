from pathlib import Path
from tempfile import TemporaryDirectory
import json, subprocess, csv, sys
inputs=Path(sys.argv[1])
condition=Path("condition.cpp").read_text().split("int main(")[0]
condition=condition.replace("a.n=n+1;","a.n=exact.n=n+1;").replace("certmatch::Table a;","certmatch::Table a,exact;").replace("a.cost[i][j]=certmatch::inf;", "a.cost[i][j]=exact.cost[i][j]=certmatch::inf;").replace("a.cost[i][j]=llround", """exact.cost[i][j]=L(__int128(L(H))*1000*min(8*capB,max(0LL,cost))/(8*capB))
          +L(H)*arc[i][j].risk/500 - 1000LL*arc[i][j].gain;
       a.cost[i][j]=llround""")
stored={(r['case'],r['mode']):r for r in map(json.loads,Path("condition_first.jsonl").read_text().splitlines())}
stored.update({(r["case"],0):r for r in map(json.loads,Path("../../pareto/chain_first.jsonl").read_text().splitlines()) if r["solver"]=="none"})
headers=dict(bound="n chains upper_ap upper_single upper_packed single_charge packed_charge sec",
             replay="solver score loggain risk bill_fraction total_charge positive_prefix packed_stronger upper_route",
             error="quartile mode choices top1 top3 nll rank entropy maxprob")
out={k:[] for k in headers}
with TemporaryDirectory() as td:
  p=Path(td)
  subprocess.run(['g++','-std=c++17','-O3','-march=native','-x','c++','-','-o',p/'audit'],input=condition+'\n#include "audit.cpp"\n',text=True,check=True)
  for name in sorted(set(x[0] for x in stored if x[1]==2)):
    (p/'route').write_text('\n'.join(stored[name,t]['order'] for t in (0,2,3,4)))
    s=subprocess.run([p/'audit',p/'route'],input=(inputs/(name+'.in')).read_text(),capture_output=True,text=True)
    if s.returncode:raise RuntimeError((s.returncode,s.stderr))
    for line in s.stdout.splitlines():
      k,*r=line.split(',')
      if k=='replay':assert abs(float(r[1])-stored[name,int(r[0])]['score'])<1.e-7
      if k=='bound':print(name,r,flush=True)
      out[k].append([name]+r)
for k in out:
  with open('audit_'+k+'.csv','w')as f:
    w=csv.writer(f);w.writerow(['case']+headers[k].split());w.writerows(out[k])
