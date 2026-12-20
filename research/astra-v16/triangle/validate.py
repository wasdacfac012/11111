import sys
from pathlib import Path
from build import single,apply
src=single(apply(Path(sys.argv[1]).read_text()))
index=src.index('int main(')
Path(sys.argv[2]).write_text(src[:index]+Path(__file__).with_name('check_tile.inc').read_text())
