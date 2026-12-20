from pathlib import Path
import sys
src=Path(sys.argv[1]).read_text()
i=src.index('inline void keep(const Seq&p){',src.index('#elif ASTRA_PART == 3'))
pos=src.index(' Sol a=eval(p);',i)+len(' Sol a=eval(p);')
src=src[:pos]+'''
 if(a.bill<=capB)for(int i=0;i<n;i++)fprintf(stderr,"%d%c",p[i]+1,i==n-1?'\\n':' ');
'''+src[pos:]
Path(sys.argv[2]).write_text(src)
