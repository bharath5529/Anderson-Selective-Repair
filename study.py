from solver import *
from multiprocessing import Pool
from pathlib import Path
def write(name,seq):
    with open(name+'.csv','w',newline='') as fh:
        w=None
        for group in seq:
            if not w:
                w=csv.DictWriter(fh,fieldnames=group[0]);w.writeheader()
            w.writerows(group);fh.flush()
def record(p,f,seed,n,modes,methods,reps=1,cap=300):
    rng=np.random.default_rng(seed+345)
    for mode in modes:
        run={k:[] for k in methods}
        for _ in range(reps):
            for name in rng.permutation(methods):
                x,r=solve(p,name,mode,seed,cap=cap)
                run[name].append(r['ms'])
                if name=='Switch':assert r['bad']==0
                if len(run[name])==reps:
                    r['ms']=float(np.median(run[name]))
                    yield dict(f=f,seed=seed,n=n,mode=mode,method=name,**r)
def large():
    for n in [1024,2048,4096]:
        for f in ['Gauss','Rational','Exp']:
            for s in range(720,723):
                p=Model(f,s,4,n,.83)
                yield list(record(p,f,s,n,['one32'],['Switch','Whole','Lean','Newton','AAoptD','AAP'],cap=100))
                del p
def worker(spec):
    f,s,stage=spec
    p=Model(f,s,4,96)
    if stage=='primary':
        return list(record(p,f,s,96,['clean','fp32ls','one32','all32','one16'],['Whole','ACSA','Lean','Switch','Newton','AAoptD','AAP']))
    return list(record(p,f,s,96,['one32','one16','periodic'],['Switch','NoDetect','NoNewton','NoLean']))
if __name__=='__main__':
    if 'large' in sys.argv:write('large',large())
    else:
        with Pool(6) as pool:
            for stage in ['primary','removal']:
                fs=families if stage=='primary' else ['Gauss','Critical','Hetero']
                write(stage,pool.imap(worker,itertools.product(fs,range(600,630),[stage])))
