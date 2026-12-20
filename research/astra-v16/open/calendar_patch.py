"""Apply synchronous time-slot prices to V15a, V16a or an extracted flat source."""
from pathlib import Path
def apply(source: str) -> str:
    i=source.find("namespace fused_part1 {")
    j=source.find("namespace fused_part2 {",max(i,0))
    if i<0:i=0
    if j<0:j=len(source)
    s=source[i:j]
    def change(before,after):
        nonlocal s
        assert s.count(before)==1,before
        s=s.replace(before,after)
    code=Path(__file__).with_name("calendar.inc").read_text()
    change('    void makeLayer(int t)',code+'    void makeLayer(int t)')
    change('prepareFlow();adjustRows();','prepareFlow();adjustRows();initCalendar();')
    change('makeLayer(t);','makeLayer(t);layerCalendar(t);')
    change('float score=x.score+pressure(x.rem);','float score=x.score+pressure(x.rem);const Calendar cv=parentCalendar(x.rem);')
    change('float cost=score+o.factor;', 'float cost=score+o.factor+conditionalCalendar(cv,j);')
    return source[:i]+s+source[j:]
if __name__=='__main__':
    import sys
    Path(sys.argv[2]).write_text(apply(Path(sys.argv[1]).read_text()))
