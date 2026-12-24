from run import *
def paired():
    for f,s,mode in itertools.product(families,range(30),['clean','single','two','periodic']):
        yield(dict(f=f,seed=s),dict(mode=mode),['Lean'])
def audit():
    data=[]
    for f,seed in itertools.product(families,range(30)):
        p=Model(f,seed)
        x=p.start;y=p.map(x)
        b=p.score(x,y)
        assert np.max(p.A@p.d/p.d)<=p.q+1e-13
        assert p.score(y,p.map(y))<=p.q*b+1e-12
        z=y.copy();z[seed%4]+=3*p.d[seed%4]*b
        mask=np.max(abs(z-y),axis=1)>2*p.q*b*p.d
        assert sum(mask)==1
        for pick in itertools.product((0,1),repeat=4):
            ids=np.array(pick,bool)
            v=np.where(ids[:,None],z,y)
            merged=np.where(ids[:,None],p.block(z),p.block(y))
            direct=p.map(v)
            assert np.allclose(p.combine(merged),direct,atol=1e-12,rtol=0)
            if np.any(mask&ids):assert p.score(v,direct)>p.q*b
        data.append(dict(f=f,seed=seed,checks=16,excluded=8))
    write('audit',[data])
if __name__=='__main__':
    audit()
    with Pool(5) as pool:write('lean',pool.imap(work,paired(),chunksize=2))
