"""Cross-check the row-normalized Gaussian map with Toeplitz products."""
from timing import *
from scipy.linalg import matmul_toeplitz
class Fast(Model):
 def __init__(self,n):
    # Assemble the same n-dependent forcing without building the dense midpoint kernel.
    super().__init__('Gauss',2300,4,32,.83)
    from solver import gl,kernel
    rng=np.random.default_rng(2300)
    rng.uniform(.2,1,(4,4))
    a=rng.uniform(.1,.9,(4,1))*rng.choice([-1.,1.],(4,1))
    b=rng.uniform(.1,2,(4,1))
    t=self.t=(np.arange(n)+.5)/n
    self.ex=a*np.exp(-b*t)
    u,w=gl()
    L=kernel('Gauss',t,u)*w
    val=self.nonlin(a*np.exp(-b*u))@(L/L.sum(1,keepdims=True)).T
    self.start=self.g=self.ex-self.A@val
    self.col=np.exp(-18*(np.arange(n)/n)**2)
    self.den=matmul_toeplitz(self.col,np.ones(n))
 def block(self,x):
    return matmul_toeplitz(self.col,self.nonlin(x).T).reshape(-1,len(x)).T/self.den
if __name__=='__main__':
 p=Fast(1024)
 d=Model('Gauss',2300,4,1024,.83)
 assert np.allclose(p.g,d.g,atol=1e-13,rtol=0)
 for x in [d.g,d.ex,np.random.default_rng(42).normal(size=d.g.shape)]:
    assert np.max(abs(p.map(x)-d.map(x)))<1e-13
 with open('structured.csv','x',newline='') as out:
    writer=None
    for n in [8192,16384]:
        p=Fast(n)
        for method in ['LeanN','WholeN','Switch']:
            x,r=solve(p,method,'one16',2300)
            # Separately evaluate the actual dense residual in 256-row chunks.
            from solver import kernel
            def dense(t):
                K=kernel('Gauss',t,p.t)
                return p.nonlin(x)@(K/K.sum(1,keepdims=True)).T
            y=p.combine(np.hstack([dense(p.t[i:i+256]) for i in range(0,n,256)]))
            row=dict(n=n,method=method,dense_score=p.score(x,y),**r)
            assert row['dense_score']<=1e-8
            if not writer:
                writer=csv.DictWriter(out,fieldnames=row)
                writer.writeheader()
            writer.writerow(row)
            out.flush()
