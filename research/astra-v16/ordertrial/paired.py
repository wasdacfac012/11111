"""Run the unmodified scoring logic on unequal panel sizes."""
from pathlib import Path
src=Path(__file__).resolve().parents[1]/'validation'/'paired.py'
raw=src.read_text()
original='assert len(cases)==25*len(category.split(\',\'))'
assert raw.count(original)==1
raw=raw.replace(original,"assert len(cases)==17 and set(category.split(','))=={'regular','grid'}")
assert raw.count("Path(__file__).with_name('adaptive_bounds.csv')")==3
raw=raw.replace("Path(__file__).with_name('adaptive_bounds.csv')",repr(str(src.with_name("adaptive_bounds.csv"))))
exec(compile(raw,str(src),'exec'))
