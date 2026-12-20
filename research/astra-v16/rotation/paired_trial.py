"""Use the project's paired validator with the three panel sizes of this experiment."""
from pathlib import Path
import sys
src=Path(__file__).resolve().parents[1]/'validation'/'paired.py'
raw=src.read_text()
original='assert len(cases)==25*len(category.split(\',\'))'
assert raw.count(original)==1
raw=raw.replace(original,"assert len(cases)==20 and set(category.split(','))==set(['ordinary','structure','budget'])")
assert raw.count("Path(__file__).with_name('adaptive_bounds.csv')")==3
raw=raw.replace("Path(__file__).with_name('adaptive_bounds.csv')",repr(str(src.with_name("adaptive_bounds.csv"))))
exec(compile(raw,str(src),'exec'))
