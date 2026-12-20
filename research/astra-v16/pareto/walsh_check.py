"""Verify pure compiled projection is identical to the development branch under fixed work."""
from pathlib import Path
import sys,json,subprocess
if sys.argv[1]=='extract':
    from chain_walsh_patch import patch
    s=patch(Path(sys.argv[2]).read_text())
    a=s.index('namespace fused_part3 {');b=s.index('vector<int> invoke(double budget',a)
    s=s[a:b].replace('configure(o,argc,argv);','configure(o,argc,argv);o.width=450;o.passes=1;o.freeEnd=0;o.diag=1;')
    Path(sys.argv[3]).write_text('#include <bits/stdc++.h>\n#include <immintrin.h>\nusing namespace std;\n'+s+'''
}
int main(int argc,char**argv){
 using namespace fused_part3;
 routing::AstraTextReader f;if(!f.load()||!f.finish())return 2;
 int ret=entry(argc,argv);if(ret)return ret;
 for(int x:routing::ans)cout<<x+1<<" ";cout<<"\\n";return 0;
}
''')
else:
    I=Path(sys.argv[2]);exe=Path(sys.argv[1]).resolve();count=0
    for line in Path('chain_first.jsonl').read_text().splitlines():
        r=json.loads(line)
        if r['solver']!='quadratic':continue
        p=I/(r['case']+'.in')
        proc=subprocess.run([exe,'auto','4.04','14035119'],input=p.read_bytes(),capture_output=True,timeout=4.30)
        assert proc.returncode==0 and proc.stdout.decode().strip()==r['order'],(r['case'],proc.stderr)
        count+=1
    print(json.dumps(dict(matched=count)))
