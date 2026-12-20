import sys
from pathlib import Path
from build import single,apply
p=Path(__file__).parent
s=single(apply(Path(sys.argv[1]).read_text()),(p.parent/'validation/AstraJoint.cpp').read_text())
Path(sys.argv[2]).write_text(s[:s.rindex('int main(')]+(p/'test.inc').read_text())
