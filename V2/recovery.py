from model import *
import pandas as pd
from run import write
def recover():
    core=pd.concat([pd.read_csv(f+'.csv') for f in ['core','lean','fresh']])
    for _,r in core[core.ok==0].iterrows():
        fresh=r.seed>=400
        p=Model(r.f,int(r.seed),8 if fresh else 4)
        x,old=solve(p,r.method,r['mode'],int(r.seed),-.005 if fresh else .01)
        assert not old['ok'] and abs(old['score']-r.score)<1e-7
        p.start=x
        y,new=solve(p,'Newton',cap=30)
        yield [dict(f=r.f,seed=r.seed,mode=r['mode'],method=r.method,old_score=r.score,**new)]
def precision():
    data=pd.read_csv('sweep.csv')
    for _,r in data[data.prec==32].iterrows():
        p=Model('Exp',60,q=r.q,prec=32)
        x,rec=solve(p,r.method,r['mode'],60,depth=int(r.depth),tol=1e-4)
        ref=Model('Exp',60,q=r.q)
        y,res=solve(ref,'Newton',tol=1e-11)
        assert res['ok']
        gap=np.max(abs(x-y)/ref.d[:,None])
        yield [dict(mode=r['mode'],method=r.method,depth=r.depth,q=r.q,score32=rec['score'],gap=gap,within=int(gap<=1e-4),violations=rec['bad'])]
if __name__=='__main__':
    write('precision',precision());write('recovery',recover())
