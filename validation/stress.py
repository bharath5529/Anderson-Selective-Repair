from timing import *
import inspect,solver,time,itertools
src=inspect.getsource(solve)
for a,b in [('trace=None','trace=None,window=8,factor=.1'),('len(scores)>=8 and s>.1*scores[-8]','len(scores)>=window and s>factor*scores[-window]'),("if mode=='one16':","""if mode in ('two16','four16'):
            ids=(idx+np.arange(2 if mode=='two16' else 4))%m
            z[ids]=z[ids].astype('e')
        if mode=='one16':""")]:
 assert src.count(a)==1
 src=src.replace(a,b)
ns=vars(solver).copy()
exec(src,ns)
variant=ns['solve']
class Love(Model):
 def __init__(self,a,s,n=128):
    self.f='Love'
    self.integral=False
    self.m=n
    t=(np.arange(n)+.5)*2/n-1
    self.A=(2/n/np.pi)*a/(a*a+(t[:,None]-t)**2)
    self.q=self.A.sum(1).max()
    assert self.q<1
    self.g=np.ones((n,1))
    self.d=np.ones(n)
    self.C=np.linalg.inv(np.eye(n)-self.A)
    self.ex=np.linalg.solve(np.eye(n)-self.A,self.g)
    self.start=np.random.default_rng(s).uniform(0,1,(n,1))
def tests():
 for f in ('Gauss','Critical'):
    for s in range(2400,2430):
        p=Model(f,s,4,96,.83 if f=='Gauss' else .999)
        for mode in ['one16','two16','four16']:
            for name in ['WholeN','LeanN','Switch']:
                yield 'precision',p,s,mode,name,8,.1,0
        for win in (4,8,12):
            for factor in (.05,.1,.25):
                yield 'trigger',p,s,'one16','Switch',win,factor,0
 for a in (.1,.5,1.):
    for s in range(2500,2530):
        p=Love(a,s)
        for mode in ['clean','one16']:
            for name in ['WholeN','LeanN','Switch','Newton']:
                yield 'love',p,s,mode,name,8,.1,a
def stress():
 with open('stress.csv','x',newline='') as out:
    w=None
    for experiment,p,s,mode,name,win,factor,a in tests():
        tr=[]
        x,r=variant(p,name,mode,s,window=win,factor=factor,trace=tr)
        scores=np.array([v[1] for v in tr]+[r['score']])
        excess=max(scores[1:]-p.q*scores[:-1])
        assert excess<1e-10 and r['bad']==0 and np.isfinite(x).all()
        if experiment=='trigger' and win==8 and factor==.1:
            y,base=solve(p,name,mode,s)
            assert np.array_equal(x,y) and r['steps']==base['steps']
        if a:assert r['err']<=r['score']+1e-10
        row=dict(experiment=experiment,f=p.f,seed=s,mode=mode,method=name,window=win,factor=factor,alpha=a,excess=excess,**r)
        if not w:
            w=csv.DictWriter(out,fieldnames=row)
            w.writeheader()
        w.writerow(row)
def audit():
 total=accepted=excluded=0
 for seed in range(2600,2630):
    rng=np.random.default_rng(seed)
    for q in (.6,.94,.999):
        m=6
        A=rng.random((m,m))
        A*=q/A.sum(1,keepdims=True)
        g=rng.normal(size=m)
        C=np.linalg.inv(np.eye(m)-A)
        T=lambda x:g+A@x
        E=lambda x:C@abs(T(x)-x)
        root=np.linalg.solve(np.eye(m)-A,g)
        x=rng.normal(size=m)
        y=T(x)
        S=max(E(x))
        rad=q*S+A@E(x)
        assert np.all(abs(x-root)<=E(x)+1e-10)
        assert max(E(y))<=q*S+1e-10
        z=root.copy()
        z[::2]=y[::2]+1.1*rad[::2]
        mask=abs(z-y)>rad
        for v in itertools.product([False,True],repeat=m):
            ok=max(E(np.where(v,z,y)))<=q*S
            total+=1
            excluded+=int(any(mask & v))
            accepted+=int(ok)
            assert not (ok and any(mask & v))
 print('Masks, excluded, accepted:',total,excluded,accepted)
 for f in ['Gauss','Critical','Hetero']:
    for s in range(2600,2630):
        p=Model(f,s,4,96)
        for mode in ('clean','one16','periodic'):
            _,r=solve(p,'Lean',mode,s)
            assert r['rows']<=p.m*(1+2*r['steps'])
            assert r['checks']<=1+4*r['steps']
 print('270 aggregate work checks passed')
def overhead():
 with open('profile.csv','x',newline='') as out:
    writer=None
    for n in (96,1024):
        for s in range(2700,2715):
            p=Model('Gauss',s,4,n,.83)
            original=p.block
            def block(x):
                nonlocal elapsed
                t=time.perf_counter()
                v=original(x)
                elapsed+=time.perf_counter()-t
                return v
            p.block=block
            for mode in ['clean','one16']:
                for method in np.random.default_rng(s).permutation(['LeanN','WholeN','Switch']):
                    elapsed=0
                    _,r=solve(p,method,mode,s)
                    row=dict(n=n,seed=s,mode=mode,method=method,block_ms=elapsed*1000,other_ms=r['ms']-elapsed*1000,**r)
                    if not writer:
                        writer=csv.DictWriter(out,fieldnames=row)
                        writer.writeheader()
                    writer.writerow(row)
if __name__=='__main__':
 stress()
 audit()
 overhead()
