from pathlib import Path
s=Path('chain0.cpp').read_text()
j=s.index('   float inconsistency(');k=s.index('   void prepare(',j)
s=s[:j]+Path('hell.inc').read_text()+s[k:]
s=s.replace('penalty[x][y]=opt.chronology*min(5.f,d);','penalty[x][y]=opt.thermal*d;')
s=s.replace('      memset(mean,0,sizeof(mean));','      if(!hard)memset(squareRoot,0,sizeof(squareRoot));\n      memset(mean,0,sizeof(mean));')
s=s.replace('            mean[x][axisB]+=j*z;','            squareRoot[x][axisB][j]=sqrtf(z);mean[x][axisB]+=j*z;')
Path('chain10.cpp').write_text(s)
