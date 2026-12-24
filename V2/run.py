from model import *
from multiprocessing import Pool
def jobs(stage):
    base=['Picard','AA','Damped','Ridge','Restart','Filter','Whole','Reset','Newton','Six','Full','ACSA']
    sub=['Picard','Whole','Six','ACSA']
    if stage=='core':
        for f,s,mode in itertools.product(families,range(30),['clean','single','periodic','two']):
            methods=base if mode=='clean' else ['Whole','Reset','Six','Full','ACSA']
            yield (dict(f=f,seed=s),dict(mode=mode),methods)
    if stage=='apps':
        for f,s,mode in itertools.product(['H','Network'],range(30),['clean','single','periodic','two']):
            yield (dict(f=f,seed=s),dict(mode=mode),['Picard','AA','Newton','Whole','ACSA'] if mode=='clean' else ['Whole','ACSA'])
    if stage=='ablations':
        for f,s,mode in itertools.product(['Gauss','Hetero','Trig'],range(30,60),['single','two','random']):
            yield (dict(f=f,seed=s),dict(mode=mode),['ACSA','NoCost','NoHold','Raw','NoRank','Fixed','NoReuse','NoPre','Dynamic','Whole'])
    if stage=='sweep':
        for q,d,prec in itertools.product([.5,.7,.9,.95,.99,.999],[1,2,3,5,8,10],[32,64]):
            for mode in ['clean','single']:
                yield(dict(f='Exp',q=q,prec=prec,seed=60),dict(mode=mode,depth=d,tol=1e-4 if prec==32 else 1e-8),['Whole','ACSA'])
    if stage=='noise':
        for s,a in itertools.product(range(100,130),range(1,9)):
            yield(dict(f='Rational',seed=s),dict(mode='random',amp=10.**(-a)),['ACSA','Whole'])
    if stage=='grid':
        for f,n in itertools.product(families,[32,64,128,256,512,1024,2048]):
            yield(dict(f=f,n=n,seed=71),dict(mode='clean',tol=1e-11),['ACSA'])
def work(job):
    par,kwargs,methods=job
    p=Model(**par)
    result=[]
    for method in methods:
        x,row=solve(p,method,seed=par['seed'],**kwargs)
        result.append(dict(**par,**kwargs,method=method,**row))
    return result
def write(stage,seq):
    with open(stage+'.csv','w',newline='') as fh:
        w=None
        for group in seq:
            if not w:
                w=csv.DictWriter(fh,fieldnames=group[0]);w.writeheader()
            w.writerows(group);fh.flush()
if __name__=='__main__':
    with Pool(6) as pool:
        for st in sys.argv[1:] or ['core','apps','grid','sweep','noise','ablations']:
            print(st,flush=True)
            write(st,pool.imap(work,jobs(st),chunksize=2))
