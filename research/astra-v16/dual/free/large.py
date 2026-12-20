"""Derive a 500-job offline variant of the proof search without memoization."""
from pathlib import Path
src=Path(__file__).resolve().parent.parent/'cert.cpp'
s=src.read_text()
s=s[:s.index(' struct Entry{')]+''' bitset<Max> seen;
'''+s[s.index(' long long dominated='):]
s=s.replace('uint8_t next','uint16_t next').replace('n>128','n>500')
a=s.index(' L branch(')
s=s[:a]+''' L branch(int last,int prev,int x,int cnt,L val){
'''+s[s.index('   if(cnt==n)',a):]
s=s.replace('   Mask tried=seen;','   auto tried=seen;')
s=s.replace('((tried>>j)&1)','tried[j]').replace('((seen>>j)&1)','seen[j]').replace('tried|=(Mask(1)<<j);','tried.set(j);')
s=s.replace('L child=branch(j,last,y,cnt+1,z,seen|(Mask(1)<<j));','seen.set(j);L child=branch(j,last,y,cnt+1,z);seen.reset(j);')
s=s.replace(' if(!w->proof&&(argc<8||stoi(argv[7])))w->cache.resize(1<<20);','')
s=s.replace('downward(Z(T)*c.C,capB),{});','downward(Z(T)*c.C,capB));')
s=s.replace('K+1)*n>3000000','K+1)*n>3800000')
s=s.replace(' int exceeded=0;', ' long long exceeded=0;')
Path('large.cpp').write_text(s)
