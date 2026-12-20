"""Paired development regression on explicitly non-Smith precedence orders."""
from pathlib import Path
import sys,csv,os
src=Path(__file__).resolve().parents[1]/'validation'/'paired.py'
if __name__=='__main__':
    root=Path(sys.argv[1])
    original=root/'nonsmith'/'metadata.csv'
    manifest=root/'inputs.sha256'
    with original.open()as f:
        manifest.write_text(''.join(r['sha256']+'  nonsmith/'+r['case']+'.in\n'for r in csv.DictReader(f)))
raw=src.read_text()
original='assert len(cases)==25*len(category.split(\',\'))'
assert raw.count(original)==1
raw=raw.replace(original,"assert len(cases)==10 and category=='nonsmith'")
assert raw.count("Path(__file__).with_name('adaptive_bounds.csv')")==3
raw=raw.replace("Path(__file__).with_name('adaptive_bounds.csv')",repr(str(src.with_name("adaptive_bounds.csv"))))
exec(compile(raw,str(src),'exec'))
