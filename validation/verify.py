import csv
from pathlib import Path
def records(name,n):
    with (Path(__file__).resolve().parent/(name+'.csv')).open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==n
    return rows
for name,n in [('fresh',1080),('stress',1800),('scale',3),('profile',180),('structured',6)]:
    for row in records(name,n):
        assert int(row['ok'])==1 and float(row['score'])<=1e-8
        if name=='structured':assert float(row['dense_score'])<=1e-8
        if row.get('experiment')=='love':assert float(row['err'])<=9.92e-9
r=records('contrasts',12)
for m,w in [('Switch',85),('LeanN',83)]:
    assert sum(int(i['wins']) for i in r if i['base']=='WholeN' and i['method']==m)==w
assert all(float(i['holm'])<.001 for i in r if i['base']=='WholeN')
print('Validation archive checks passed')
