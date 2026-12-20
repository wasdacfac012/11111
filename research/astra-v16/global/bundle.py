from pathlib import Path
import re,sys
p=Path(__file__).resolve().parent
done=set()
def collect(name):
 if name in done:return ''
 done.add(name)
 s=(p/name).read_text()
 s=s.replace('#pragma once','')
 s=re.sub(r'^#include "([A-Za-z0-9_.]+)"\s*$',lambda m:collect(m.group(1)),s,flags=re.M)
 return '// '+name+'\n'+s+'\n'
name=sys.argv[1] if len(sys.argv)>1 else 'joined.cpp'
dest=sys.argv[2] if len(sys.argv)>2 else 'Astra_DualSupport.cpp'
Path(dest).write_text(collect(name))
