#!/usr/bin/env python3
"""Regenerate stored research data and verify bytes; does not overwrite files."""
from make_bench_data import *
def check(root,cases):
    official={r['case']:r for r in csv.DictReader((root/'manifest.csv').open())}
    count=0
    for b,w,m in cases:
      case=m['case'];r=official[case]
      assert mod.digest(b)==r['sha256']==mod.digest((root/'inputs'/f'{case}.in').read_bytes())
      assert mod.digest(w)==r['witness_sha256']==mod.digest((root/'witnesses'/f'{case}.out').read_bytes())
      assert b==(root/'inputs'/f'{case}.in').read_bytes() and w==(root/'witnesses'/f'{case}.out').read_bytes()
      count+=1
    assert count==len(official)
    print(root.name,'PASS',count,'manifest_sha',mod.digest((root/'manifest.csv').read_bytes()))
def main():
    key=hashlib.sha256(b'Astra-12-public-development-2026-12-20').digest()
    dev=list(selected(key,'D1','V1',[1,2,3,4,5,7,11,12,13,15,20,24],'development'))
    dev+=list(selected(key,'D2','V2',[1,3,4,5,8,10,12,13,20,23,25],'development'))
    dev+=list(stress(key,'DS','development'))
    check(BASE/'dev',dev)
    hist=list(history('I','HI',[1,2,3,5,7,12,20,25,32,40,54,67,70,75]))
    hist+=list(history('J','HJ',[1,2,3,5,7,12,20,25,32,40,54,67,70,75]))
    check(BASE/'historical',hist)
    key=bytes.fromhex((BASE/'blind'/'blind_seed_revealed.txt').read_text().strip())
    assert mod.digest(key) in (BASE/'blind_seed_commit.txt').read_text()
    blind=list(selected(key,'B1','V1',list(range(1,26)),'blind-ordinary'))+list(stress(key,'BS','blind-stress'))
    check(BASE/'blind',blind)
if __name__=='__main__':main()
