from pathlib import Path
import re
here=Path(__file__).resolve().parent
root=here/'project'
def inc(m):
 name=m.group(1)
 return '// Module '+name+'\n'+(root/name).read_text()+'\n'
data=re.sub(r'^#include "([^"]+)"',inc,(root/'main.cpp').read_text(),flags=re.M)
assert '#include "' not in data
(here/'Astra_V17.cpp').write_text(data)
