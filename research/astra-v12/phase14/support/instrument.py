"""Compile in a build-only directory. Original Price and Tide untouched."""
from pathlib import Path
import subprocess
p=Path(__file__).resolve().parent.parent
s=(p/'AstraPrice.cpp').read_text()
needle='offer(p);++passes;bank.push_back'
assert s.count(needle)==1
stub="""if(v.bill<=capB){
  cerr<<"candidate "<<H<<" "<<Q+v.arcs.gain<<" "<<v.arcs.risk<<" "<<v.bill;
  for(int j:p)cerr<<" "<<j+1;
  cerr<<"\\n";
 }
 """
s=s.replace(needle,stub+needle)
# retain competitive leaves for the separation diagnostic as well
s=s.replace('++leaf;ZZ old=', '''++leaf;
 if(leaf<=10000){cerr<<"leaf 0 "<<Q+g<<" "<<r<<" "<<fixedBill+c;for(int a:path)cerr<<" "<<a+1;cerr<<"\\n";}
 ZZ old=''')
f=p/'bin/price_instrumented.cpp';f.write_text(s)
subprocess.run(['g++','-O3','-std=c++17',str(f),'-o',str(p/'bin/price_instrumented')],check=True)
