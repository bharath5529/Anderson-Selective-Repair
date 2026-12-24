from study import *
from scipy.optimize import root
class Green(Model):
    """Dirichlet Green matrix with two standard nonlinear right-hand sides."""
    def __init__(self,f,seed,n=128):
        self.f=f
        self.m=n
        self.t=t=np.arange(1,n+1)[:,None]/(n+1)
        self.G=(np.minimum(t,t.T)-t*t.T)/(n+1)
        self.d=np.ones(n)
        rng=np.random.default_rng(seed)
        if f=='Bratu':
            a=[.35,.5,.7][seed%3]
            self.lam=8*a*a/np.cosh(a)**2
            self.A=self.lam*np.e*self.G
            self.ex=2*np.log(np.cosh(a)/np.cosh(a*(2*t-1)))
            self.start=rng.uniform(0,1,(n,1)) if seed%10 else np.zeros((n,1))
        else:
            self.A=6*self.G
            self.start=rng.uniform(-.5,0,(n,1)) if seed%10 else t*(t-1)
        self.q=max(self.A.sum(1))
        self.C=np.linalg.inv(np.eye(n)-self.A)
        assert self.q<1
        sol=root(lambda u:(u[:,None]-self.map(u[:,None])).ravel(),self.start.ravel(),tol=1e-12)
        self.reference=sol.x[:,None]
        assert self.score(self.reference,self.map(self.reference))<1e-11
        if f!='Bratu':self.ex=self.reference
    def block(self,x):return x
    def combine(self,x):
        if self.f=='Bratu':return self.lam*(self.G@np.exp(np.clip(x,0,1)))
        return -.5*(self.G@(np.clip(x,-.5,0)+self.t+1)**3)
def test_benchmark(job):
    f,s=job
    p=Green(f,s)
    return list(record(p,f,s,128,['clean','fp32ls','one32','all32'],['AAoptD','AAP','Switch','Lean','Whole','Picard','Newton']))
def verify():
    for n in (32,64,128,256,512):
        for s in range(3):
            p=Green('Bratu',s,n)
            yield [dict(n=n,theta=[.35,.5,.7][s],err=max(abs(p.reference-p.ex).ravel()),q=p.q)]
if __name__=='__main__':
    write('green_grid',verify())
    with Pool(5) as pool:write('green',pool.imap(test_benchmark,itertools.product(['Bratu','MGH'],range(780,810))))
