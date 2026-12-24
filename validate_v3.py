from analysis_v3 import *
from benchmarks import Green
N={'primary':10500,'removal':1080,'green':1680,'matched':4500,'tolerance':1080,'large':162,'serial':450}
allrows=[]
for file,count in N.items():
    t=read(file)
    assert len(t)==count and t.notna().all().all()
    t=t[t.method=='Switch']
    print(file,count,len(t),t.ok.sum(),t.bad.sum(),t.score.max(),sum(t.newton_at>0))
    allrows.append(t)
d=pd.concat(allrows)
print('Switch',len(d),d.ok.sum(),d.bad.sum(),sum(N.values()))
g=read('green_grid')
assert len(g)==15 and (g.q<1).all()
for f in ['Bratu','MGH']:
    for s in range(780,810):
        p=Green(f,s)
        for mode in ['clean','one32','all32','fp32ls']:
            x,r=solve(p,'Switch',mode,s)
            assert np.max(abs(x-p.reference))<1.001e-8
            assert np.max(abs(p.map(x)-x))<=1.001e-8
print('240 independent solution comparisons passed')
checks=0
for f in families:
    for seed in range(600,630):
        p=Model(f,seed,n=96)
        x=p.start;y=p.map(x);score=p.score(x,y)
        R=p.q*score*p.d+p.A@(p.C@np.max(abs(x-y),axis=1))
        assert np.all(R<=2*p.q*score*p.d+1e-11)
        for j in range(4):
            z=y.copy();z[j]+=1.01*R[j]
            assert p.score(z,p.map(z))>p.q*score
            checks+=1
print(checks,'exclusion checks passed')
r=read('replay')
assert len(r)==836 and all(r.groupby('method').original_records.sum()==722)
assert len(read('paired'))==24
print('Including the replay:',sum(N.values())+len(r),'records,',d.ok.sum()+r[r.method=='Switch'].ok.sum(),'Switch successes')
