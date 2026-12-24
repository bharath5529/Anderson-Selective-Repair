import os
for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np, time, itertools, csv, sys
from functools import lru_cache
from scipy.special import roots_legendre
from scipy.sparse.linalg import gmres,LinearOperator
families=['Exp','Poly','Trig','Gauss','Rational','Abel','Sine','Volterra','Critical','Hetero']
@lru_cache(None)
def gl():
    u,w=roots_legendre(128)
    return (1+u)/2,w/2
def kernel(f,t,u):
    z=t[:,None]
    return {'Poly':lambda:1+(z+u)**3,'Trig':lambda:1+.75*np.sin(6*np.pi*z*u),
            'Gauss':lambda:np.exp(-18*(z-u)**2),'Rational':lambda:1/(1+6*(z-u)**2),
            'Abel':lambda:np.exp(-z*u),'Critical':lambda:1+.01*z*u,
            'Hetero':lambda:.2+np.cos(4*z+u)**2}.get(f,lambda:np.exp(-2*z*u))()
class Model:
 def __init__(self,f='Exp',seed=0,m=4,n=64,q=None,prec=64):
    self.f=f
    rng=np.random.default_rng(seed)
    dt=self.dt=np.float64 if prec==64 else np.float32
    if q is None:q={'Critical':.999,'H':.6,'Network':.92}.get(f,.94)
    t=(np.arange(n)+.5)/n
    if f=="Abel":t=t**2
    self.t=t
    self.integral=f not in ('H','Network')
    if f=='Network':
        i,j=np.loadtxt(__import__('pathlib').Path(__file__).parent/'V2'/'karate.txt',dtype=int).T
        m=34
        W=np.zeros((m,m));W[i,j]=W[j,i]=1
        assert W.sum()==156
        A=q*W/W.sum(1,keepdims=True)
        d=np.ones(m)
        g=(1-q)*rng.uniform(-1,1,(m,1))
        self.ex=np.linalg.solve(np.eye(m)-A,g)
        self.start=g.copy()
    elif f=='H':
        self.omega=q
        m=n
        self.K=(q*.5/n*t[:,None]/(t[:,None]+t)).astype(dt)
        s=self.K.sum(1)
        A=self.K/(1-2*s[:,None])**2
        d=np.ones(m)
        q=max(A.sum(1))
        assert q<1 and max(s)<.25
        g=np.zeros((m,1))
        self.start=rng.uniform(1,2,(m,1))
        self.ex=np.ones_like(g)
        for _ in range(100):
            nxt=1/(1-self.K@self.ex)
            if np.max(abs(nxt-self.ex))<1e-14:break
            self.ex=nxt
    else:
        d=np.geomspace(1,8 if f=='Hetero' else 2,m)
        W=rng.uniform(.2,1,(m,m))+np.eye(m)*m*.65
        W/=W.sum(1,keepdims=True)
        A=q*d[:,None]*W/d[None,:]
        a=rng.uniform(.1,.9,(m,1))*rng.choice([-1.,1.],(m,1))
        if f=='Critical':a*=.05
        b=rng.uniform(.1,2,(m,1))
        self.ex=a*np.exp(-b*t)
        u,w=gl()
        if f=='Volterra':
            self.K=np.tril(np.ones((n,n)))/n
            np.fill_diagonal(self.K,.5/n)
            val=np.array([z*(self.nonlin(a*np.exp(-b*z*u))@w) for z in t]).T
        else:
            v=t
            u=u**2 if f=='Abel' else u
            K=kernel(f,t,v)
            self.K=K/K.sum(1,keepdims=True)
            L=kernel(f,t,u)*w
            val=self.nonlin(a*np.exp(-b*u))@(L/L.sum(1,keepdims=True)).T
        g=self.ex-A@val
        self.start=g.copy()
        self.K=self.K.astype(dt)
    self.q=q
    self.d=d.astype(dt)
    self.A=A.astype(dt)
    self.C=np.linalg.inv(np.eye(m)-A).astype(dt)
    self.g=g.astype(dt)
    self.start=self.start.astype(dt)
    self.m=m
 def nonlin(self,x):
    return np.sin(x) if self.f=='Sine' else np.tanh(x)
 def block(self,x):
    if self.integral:return self.nonlin(x)@self.K.T
    if self.f=='H':return np.clip(x,1,2)
    return x
 def combine(self,b):
    if self.f=='H':return 1/(1-self.K@b)
    return self.g+self.A@b
 def score(self,x,y):
    return np.max((self.C@np.max(abs(y-x),axis=1))/self.d)
 def map(self,x):return self.combine(self.block(x))
def solve(p,name,mode='clean',seed=0,amp=.01,depth=3,cap=300,tol=1e-8,trace=None):
    start=time.perf_counter()
    policy=name
    hybrid=name in ('Switch','NoDetect','NoNewton','NoLean','WholeN','LeanN')
    if hybrid:name={'WholeN':'Whole','LeanN':'Lean'}.get(policy,'ACSA')
    lean_at=newton_at=forced=events=0
    scores=[]
    previous=None
    x=p.start.copy()
    m=p.m
    rows=checks=reject=mixed=bad=steps=accepted=skips=0
    F=[];Y=[]
    ban=np.zeros(m,int);pause=0;pre=0
    def B(u):
        nonlocal rows
        rows+=len(u)
        return p.block(u)
    def test(v,b):
        nonlocal checks
        checks+=1
        y=p.combine(b)
        return y,p.score(v,y)
    y,s=test(x,B(x))
    while steps<cap and s>tol and np.isfinite(s):
        steps+=1
        if trace is not None:trace.append([steps,float(s),rows/m])
        if hybrid:
            if previous is not None and s>p.q*previous+1e-10:bad+=1
            previous=s
            if policy!='NoNewton' and name!='Newton' and len(scores)>=8 and s>.1*scores[-8]:
                name='Newton';newton_at=steps
            elif name=='ACSA' and policy!='NoLean' and (reject or pre):
                name='Lean';lean_at=steps
            scores.append(s)
        r=y-x
        if name=='Picard' or (name in ('ACSA','Fixed','NoRank','NoReuse','NoHold','Raw','NoPre','Pause') and pause>0):
            x=y;y,s=test(x,B(x));pause-=1;continue
        if name=='Newton':
            scale=np.sqrt(np.finfo(x.dtype).eps)*(1+np.linalg.norm(x))
            def mv(v):
                nonlocal checks
                if not np.any(v):return v
                e=scale/np.linalg.norm(v)
                checks+=1
                return v-((p.combine(B(x+e*v.reshape(x.shape)))-y)/e).ravel()
            op=LinearOperator((x.size,x.size),matvec=mv,dtype=x.dtype)
            dx,info=gmres(op,r.ravel(),rtol=.01,restart=10,maxiter=2)
            z=x+dx.reshape(x.shape)
            trial,ss=test(z,B(z))
            if ss<=(p.q*s if hybrid else s):x,y,s=z,trial,ss
            else:x=y;y,s=test(x,B(x))
            continue
        if name=='Restart' and len(F)==depth+1:F=[];Y=[]
        F=(F+[r.ravel()])[-depth-1:];Y=(Y+[y.ravel()])[-depth-1:]
        if len(F)<2 or (name=='AAP' and len(F)<=depth):
            x=y;y,s=test(x,B(x));continue
        dyn=name in ('ACSA','NoHold','NoRank','Dynamic','NoReuse','Raw','NoCost','NoPre')
        k=min(depth,1 if dyn and steps<=3 else (2 if dyn and s>1e-3 else depth))
        R=np.diff(F[-k-1:],axis=0).T
        U=np.diff(Y[-k-1:],axis=0).T
        if mode=='fp32ls':
            R=R.astype('f');U=U.astype('f')
        if name=='Filter':
            keep=[];Q=[]
            lengths=np.linalg.norm(R,axis=0)
            for l in reversed(range(R.shape[1])):
                v=R[:,l].copy()
                for w in Q:v-=w*(w@v)
                nv=np.linalg.norm(v)
                if nv>max(1e-3*lengths[l],1e-6*max(lengths)):
                    keep.append(l);Q.append(v/nv)
            R=R[:,keep];U=U[:,keep]
        if name=='Ridge':
            H=R.T@R
            coeff=np.linalg.solve(H+1e-6*max(np.trace(H),1e-28)*np.eye(len(H)),R.T@r.ravel())
        else:coeff=np.linalg.lstsq(R,r.ravel().astype(R.dtype,copy=False),rcond=1e-12 if R.dtype==np.float64 else 1e-6)[0]
        z=y-(U@coeff).reshape(x.shape)
        if name=='Damped':z-=.3*(r-(R@coeff).reshape(x.shape))
        idx=seed%m
        if name=='AAP':F=[];Y=[]
        if name=='AAoptD':
            xa=z-(r-(R@coeff).reshape(x.shape))
            rp=(xa-p.combine(B(xa))).ravel()
            rq=(z-p.combine(B(z))).ravel()
            checks+=2
            diff=rp-rq
            denom=diff@diff
            beta=diff@rp/denom if denom else .5
            if not 0<beta<1:beta=.5
            z=xa+beta*(z-xa)
        if mode=='one32':z[idx]=z[idx].astype('f')
        if mode=='all32':z=z.astype('f').astype(float)
        if mode=='one16':z[idx]=z[idx].astype('e')
        if mode=='rounded':z[idx]=z[idx].astype(np.float16)
        if mode=='single':z[idx]+=amp
        if mode=='two':z[[idx,(idx+1)%m]]+=amp
        if mode=='periodic' and steps%4==0:z[(idx+steps//4)%m]+=amp
        if mode=='random':
            rng=np.random.default_rng(seed*1000+steps)
            z[rng.integers(m)]+=rng.normal(0,amp,size=x.shape[1])
        if name in ('ACSA','Fixed','NoRank','NoReuse','Raw','NoCost','NoPre'):
            z[ban>0]=y[ban>0]
            skips+=int((ban>0).sum());ban-=1
        if name in ('ACSA','Fixed','NoRank','NoReuse','NoHold','Raw','NoCost','Lean'):
            # A coordinate outside this radius cannot occur in any accepted mask.
            radius=2*p.q*s*p.d
            if hybrid:radius=p.q*s*p.d+p.A@(p.C@np.max(abs(r),axis=1))
            mask=np.max(abs(z-y),axis=1)>radius
            if policy=='NoDetect':mask[:]=False
            if np.any(mask):events+=1
            if mask[idx]:forced+=1
            pre+=int(sum(mask))
            z[mask]=y[mask]
        bz=B(z)
        trial,ss=test(z,bz)
        if name in ('AA','Ridge','Damped','Filter','Restart','AAP','AAoptD') or ss<=p.q*s:
            accepted+=1;x,y,s=z,trial,ss;continue
        reject+=1
        if name in ('Whole','Dynamic','Reset','Pause'):
            if name=='Pause':pause=3
            if name=='Reset':F=[];Y=[]
            x=y;y,s=test(x,B(x));continue
        if name in ('Six','Full'):
            by=B(y);best=None
            choices=itertools.product((0,1),repeat=m) if name=='Full' else [np.ones(m,int),*np.eye(m,dtype=int)]
            for mask in choices:
                mask=np.array(mask,bool)[:,None]
                v=np.where(mask,y,z);h,sc=test(v,np.where(mask,by,bz))
                if best is None or sc<best[0]:best=(sc,v,h,mask)
            s,x,y,mask=best
            mixed+=int(mask.sum()<m);continue
        # Rank the rejected trial by certified coordinate error or by raw residual.
        raw=np.max(abs(z-trial),axis=1)
        quality=(raw if name=='Raw' else p.C@raw)/p.d
        order=np.argsort(-quality,kind='stable') if name!='NoRank' else np.arange(m)
        prev=0
        for size in sorted(set([min(m,2**i) for i in range(int(np.ceil(np.log2(m)))+1)])):
            ids=order[prev:size]
            z[ids]=y[ids]
            if name=='NoReuse':bz=B(z)
            else:bz[ids]=B(z[ids])
            trial,ss=test(z,bz)
            prev=size
            if ss<=p.q*s or size==m:break
        if size==m and name not in ('NoCost','Lean'):
            pause=3
        if size<m:
            mixed+=1
            if name in ('ACSA','Fixed','NoRank','NoReuse','Raw','NoCost','NoPre'):ban[order[:size]]=3
        if ss>p.q*s+1e-11:bad+=1
        x,y,s=z,trial,ss
    return x,dict(lean_at=lean_at,newton_at=newton_at,events=events,target=forced,ms=(time.perf_counter()-start)*1000,steps=steps,rows=rows,batches=rows/m,checks=checks,accept=accepted,reject=reject,mixed=mixed,pre=pre,held=skips,bad=bad,score=s,ok=int(s<=tol),err=np.max(abs(x-p.ex)),rmse=np.sqrt(np.mean((x-p.ex)**2)),rel=np.linalg.norm(x-p.ex)/np.linalg.norm(p.ex),res=np.max(abs(y-x)))
