"""Independent first-proposal checks using the constrained affine coefficients."""
from solver import *
from benchmarks import Green
def check(p):
 X=[p.start]
 for _ in range(4):X.append(p.map(X[-1]))
 for label,k in [('AAP',3),('AAoptD',1)]:
    xx=np.array(X[:k+1]);yy=np.array(X[1:k+2]);F=(yy-xx).reshape(k+1,-1).T
    alpha=np.ones(k+1)/(k+1)
    Q=np.linalg.qr(np.eye(k+1)[:,:k]-np.eye(k+1)[:,k:])[0]
    alpha+=Q@np.linalg.lstsq(F@Q,-F@alpha,rcond=1e-12)[0]
    z=np.einsum('i,ijk->jk',alpha,yy)
    if label=='AAoptD':
        v=np.einsum('i,ijk->jk',alpha,xx)
        a=v-p.map(v);b=z-p.map(z)
        beta=np.sum((a-b)*a)/np.sum((a-b)**2)
        if not 0<beta<1:beta=.5
        z=v+beta*(z-v)
    actual,_=solve(p,label,cap=k+1,tol=0)
    np.testing.assert_allclose(z,actual,atol=2e-9,rtol=2e-9)
if __name__=='__main__':
 for seed in range(3):
    for f in families:check(Model(f,seed,n=96))
    for f in ('Bratu','MGH'):check(Green(f,seed+780))
 print('72 affine-form checks passed.')
