from pathlib import Path
import sys
s=Path('chains.py').read_text().replace(" run(['g++'",''' src=Path(f'chain{v}.cpp').read_text().replace('o.passes=1;o.freeEnd','o.passes=2;o.freeEnd')
 (root/f'two{v}.cpp').write_text(src)
 run(['g++' ''').replace("f'chain{v}.cpp','-o'","root/f'two{v}.cpp','-o'").replace("Path('chain'+","Path('two'+")
exec(s)
