import csv
from pathlib import Path
files='core lean apps grid noise timing ablations scaling fresh confirm sweep'.split()
for name in files+['bounds','precision','recovery']:
 data=list(csv.DictReader(open(name+'.csv')))
 print(name,len(data),sum(int(r.get('ok',r.get('within',0))) for r in data))
