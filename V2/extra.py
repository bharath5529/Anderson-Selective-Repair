from run import *
def extra():
    for f,s,mode in itertools.product(['Critical','Gauss','Hetero','Sine'],range(400,430),['clean','periodic','single','rounded']):
        yield(dict(f=f,seed=s,m=8,n=64),dict(mode=mode,amp=-.005),['Whole','Pause','ACSA','Lean'])
def trusted():
    for f,s in itertools.product(families,range(30)):
        p=Model(f,s)
        x,rr=solve(p,'Newton',tol=1e-11)
        assert rr['ok']
        for mode in ['clean','single','periodic','two']:
            for name in ['ACSA','Whole']:
                y,r=solve(p,name,mode,seed=s)
                gap=np.max(np.max(abs(x-y),axis=1)/p.d)
                assert gap<=r['score']+rr['score']+1e-11
                yield [dict(f=f,seed=s,mode=mode,method=name,gap=gap,bound=r['score'],reference=rr['score'],ok=r['ok'])]
if __name__=='__main__':
    with Pool(5) as pool:write('fresh',pool.imap(work,extra(),chunksize=2))
    write('bounds',trusted())
