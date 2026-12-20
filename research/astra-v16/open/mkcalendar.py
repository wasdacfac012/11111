from pathlib import Path
for i in (0,2):
 s=Path(f'flat{i}.cpp').read_text()
 a=s.index('    void makeLayer(int t)')
 s=s[:a]+Path('calendar.inc').read_text()+s[a:]
 s=s.replace('prepareFlow();adjustRows();','prepareFlow();adjustRows();initCalendar();')
 s=s.replace('makeLayer(t);','makeLayer(t);layerCalendar(t);')
 s=s.replace('float score=x.score+pressure(x.rem);','float score=x.score+pressure(x.rem);const Calendar cv=parentCalendar(x.rem);')
 s=s.replace('float cost=score+o.factor;', 'float cost=score+o.factor+conditionalCalendar(cv,j);')
 Path(f'flat{i+3}.cpp').write_text(s)
