from run import *
def confirm():
    for s in range(500,530):
        p=Model('Gauss',s,4,1024,.83)
        for mode in ['single','clean']:
            for method in np.random.default_rng(s).permutation(['Whole','Picard','Newton','Lean','ACSA']):
                ts=[]
                for _ in range(3):
                    _,r=solve(p,method,mode,s,amp=.003)
                    ts.append(r['ms'])
                r['ms']=np.median(ts)
                yield [dict(seed=s,mode=mode,method=method,**r)]
if __name__=='__main__':write('confirm',confirm())
