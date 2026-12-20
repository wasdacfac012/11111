"""Generate supplemental development data via the archived independent generator."""
import csv,sys,os
from pathlib import Path
archive,out=map(lambda a:Path(a).resolve(),sys.argv[1:])
out.mkdir(exist_ok=True)
sys.path.insert(0,str(archive));import generate
os.chdir(archive)
for row in csv.DictReader(open('profiles.csv')):
   if row['family']=='flat':generate.build(row,46102915,out/('G%02d.in'%int(row['point'])))
