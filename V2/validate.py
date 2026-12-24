import csv,sys,math,statistics as st
from pathlib import Path
from model import *
def records(name):
    with open(name+'.csv') as f:return list(csv.DictReader(f))
if __name__=='__main__':
    files='core lean apps grid noise timing ablations scaling fresh confirm sweep'.split()
    data=[r for file in files for r in records(file)]
    assert len(data)==16406
    capped=sum(int(r['ok'])==0 for r in data)
    assert capped==len(records('recovery'))==722
    assert all(int(r['ok']) for r in records('recovery'))
    assert sum(int(r['checks']) for r in records('audit'))==4800
    assert all(float(r['gap'])<=float(r['bound'])+float(r['reference'])+1.1e-11 for r in records('bounds'))
    for f in families+['H','Network']:
        p=Model(f,7)
        x,r=solve(p,'ACSA','single',7)
        assert r['rows']<=p.m*(1+2*r['steps'])
        assert r['checks']<=1+(2+math.ceil(math.log2(p.m)))*r['steps']
        assert abs(r['score']-p.score(x,p.map(x)))<1e-11
    for r in records('confirm_stats'):
        assert 0<=float(r['holm'])<=1
    for m in ['Whole','Picard','Lean','ACSA','Newton']:
        print(m,st.median(float(r['ms']) for r in records('confirm') if r['method']==m and r['mode']=='single'))
    print('Archive checks and 12 direct solver checks passed')
